#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PAPER_DIR="$(cd "$HERE/.." && pwd)"
MODE="${1:-all}"
OUT_DIR="${2:-$PAPER_DIR/results}"
mkdir -p "$OUT_DIR"

BUILD_TMP="$OUT_DIR/.work_c99"
mkdir -p "$BUILD_TMP"
trap 'rm -rf "$BUILD_TMP"' EXIT

CC="${CC:-gcc}"
CFLAGS_BASE="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin"

echo "=== Compiling zero-libm C99 certifier (-O0, -O2, UBSan) with $CC ==="
"$CC" -O0 $CFLAGS_BASE "$HERE/plate_groove_cert.c" -o "$BUILD_TMP/cert_O0"
"$CC" -O2 $CFLAGS_BASE "$HERE/plate_groove_cert.c" -o "$BUILD_TMP/cert_O2"
if "$CC" -O1 $CFLAGS_BASE -fsanitize=undefined -fno-sanitize-recover=all "$HERE/plate_groove_cert.c" -o "$BUILD_TMP/cert_ubsan" 2>/dev/null; then
    HAVE_UBSAN=1
else
    HAVE_UBSAN=0
fi

echo "=== Checking zero FMA, zero hwsqrt, zero x87, zero external math symbols ==="
FMA_COUNT_O0=$(objdump -d "$BUILD_TMP/cert_O0" | awk '{$0=tolower($0)} /(^|[^a-z0-9_])v?fn?m(add|sub)/{c++} END{print c+0}')
FMA_COUNT_O2=$(objdump -d "$BUILD_TMP/cert_O2" | awk '{$0=tolower($0)} /(^|[^a-z0-9_])v?fn?m(add|sub)/{c++} END{print c+0}')
X87_COUNT_O2=$(objdump -d "$BUILD_TMP/cert_O2" | awk '{$0=tolower($0)} /(^|[^a-z0-9_])f(add|mul|div|sub|sqrt)/{c++} END{print c+0}')
SQRTSD_COUNT_O2=$(objdump -d "$BUILD_TMP/cert_O2" | awk '{$0=tolower($0)} /(^|[^a-z0-9_])sqrtsd([^a-z0-9_]|$)/{c++} END{print c+0}')
EXT_MATH=$(nm -u "$BUILD_TMP/cert_O2" | awk '/(^|[^a-zA-Z0-9_])(sqrt|sin|cos|exp|log|pow|cosh|sinh|fesetround)([^a-zA-Z0-9_]|$)/{print}')

if [ "$FMA_COUNT_O0" -ne 0 ] || [ "$FMA_COUNT_O2" -ne 0 ]; then
    echo "FAIL: FMA instructions detected (O0=$FMA_COUNT_O0, O2=$FMA_COUNT_O2)"
    exit 1
fi
if [ "$SQRTSD_COUNT_O2" -ne 0 ]; then
    echo "FAIL: hardware sqrtsd detected ($SQRTSD_COUNT_O2)"
    exit 1
fi
if [ "$X87_COUNT_O2" -ne 0 ]; then
    echo "FAIL: x87 FP operations detected ($X87_COUNT_O2)"
    exit 1
fi
if [ -n "$EXT_MATH" ]; then
    echo "FAIL: unexpected external math symbols: $EXT_MATH"
    exit 1
fi

"$BUILD_TMP/cert_O0" > "$BUILD_TMP/out_O0.txt"
"$BUILD_TMP/cert_O2" > "$BUILD_TMP/out_O2.txt"
SHA_O0=$(sha256sum "$BUILD_TMP/out_O0.txt" | awk '{print $1}')
SHA_O2=$(sha256sum "$BUILD_TMP/out_O2.txt" | awk '{print $1}')

if [ "$HAVE_UBSAN" -eq 1 ]; then
    "$BUILD_TMP/cert_ubsan" > "$BUILD_TMP/out_ubsan.txt"
    SHA_UBSAN=$(sha256sum "$BUILD_TMP/out_ubsan.txt" | awk '{print $1}')
else
    SHA_UBSAN="$SHA_O0"
fi

if [ "$SHA_O0" != "$SHA_O2" ] || [ "$SHA_O0" != "$SHA_UBSAN" ]; then
    echo "FAIL: -O0 / -O2 / UBSan mismatch ($SHA_O0 vs $SHA_O2 vs $SHA_UBSAN)"
    exit 1
fi

cp "$BUILD_TMP/out_O2.txt" "$OUT_DIR/c99_cert_output.txt"
if [ "$CC" = "clang" ]; then
    AUDIT_FILE="$OUT_DIR/c99_audit_clang.txt"
else
    AUDIT_FILE="$OUT_DIR/c99_audit.txt"
fi
{
    echo "compiler: $("$CC" --version | head -n 1)"
    echo "flags: $CFLAGS_BASE"
    echo "FMA=0 (O0=$FMA_COUNT_O0, O2=$FMA_COUNT_O2)"
    echo "hwsqrt=0 (sqrtsd=$SQRTSD_COUNT_O2), x87_fp_ops=$X87_COUNT_O2, external_libm=none"
    if [ "$HAVE_UBSAN" -eq 1 ]; then
        echo "-O0 == -O2 == UBSan byte-identical SHA-256: $SHA_O0"
    else
        echo "-O0 == -O2 byte-identical SHA-256: $SHA_O0"
    fi
} > "$AUDIT_FILE"
if [ "$CC" != "clang" ]; then
    cp "$AUDIT_FILE" "$HERE/c99_audit.log"
fi

if [ "$HAVE_UBSAN" -eq 1 ]; then
    echo "FMA=0, hwsqrt=0, x87=0, -O0 == -O2 == UBSan verified ($SHA_O0)"
else
    echo "FMA=0, hwsqrt=0, x87=0, -O0 == -O2 verified ($SHA_O0; UBSan skipped)"
fi

if [ "$MODE" != "c99only" ]; then
    echo "=== Running pure-Python verification ==="
    OMP_NUM_THREADS=1 python3 -B "$HERE/verify_plate_groove.py" | tee "$OUT_DIR/python_verify.txt"
fi
