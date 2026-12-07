#!/usr/bin/env bash
#
# Reproducible, fully static build of ALLHiC_prune.
#
# Downloads and builds pinned versions of every third-party dependency into
# $PREFIX (default: <repo>/.deps), then links bin/ALLHiC_prune with -static so
# that the resulting executable has no runtime library dependencies.
#
#   ./scripts/build_static.sh              # build into <repo>/.deps
#   PREFIX=/opt/allhic ./scripts/build_static.sh
#   ./scripts/build_static.sh --clean      # remove the dependency prefix first
#
# Pinned versions:
#   zlib 1.3.1, bzip2 1.0.8, xz/liblzma 5.6.4, libdeflate 1.22, htslib 1.21
#
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
PREFIX=${PREFIX:-$ROOT/.deps}
SRC=$PREFIX/src
JOBS=${JOBS:-$(nproc 2>/dev/null || echo 4)}

ZLIB_VER=1.3.1
BZIP2_VER=1.0.8
XZ_VER=5.6.4
DEFLATE_VER=1.22
HTSLIB_VER=1.21

if [ "${1:-}" = "--clean" ]; then
    echo ">>> removing $PREFIX"
    rm -rf "$PREFIX"
fi

mkdir -p "$SRC" "$PREFIX"

export PATH=$PREFIX/bin:$PATH
export PKG_CONFIG_PATH=$PREFIX/lib/pkgconfig:$PREFIX/lib64/pkgconfig

fetch() {
    url=$1
    out=$2
    if [ ! -f "$SRC/$out" ]; then
        echo ">>> fetching $out"
        curl -fsSL --retry 3 -o "$SRC/$out.part" "$url"
        mv "$SRC/$out.part" "$SRC/$out"
    fi
}

cd "$SRC"

echo "=== [1/5] zlib $ZLIB_VER ==="
if [ ! -f "$PREFIX/lib/libz.a" ]; then
    fetch "https://github.com/madler/zlib/releases/download/v$ZLIB_VER/zlib-$ZLIB_VER.tar.gz" "zlib-$ZLIB_VER.tar.gz"
    rm -rf "zlib-$ZLIB_VER" && tar xf "zlib-$ZLIB_VER.tar.gz"
    ( cd "zlib-$ZLIB_VER" && ./configure --static --prefix="$PREFIX" && make -j"$JOBS" libz.a && make install )
fi

echo "=== [2/5] bzip2 $BZIP2_VER ==="
if [ ! -f "$PREFIX/lib/libbz2.a" ]; then
    fetch "https://sourceware.org/pub/bzip2/bzip2-$BZIP2_VER.tar.gz" "bzip2-$BZIP2_VER.tar.gz"
    rm -rf "bzip2-$BZIP2_VER" && tar xf "bzip2-$BZIP2_VER.tar.gz"
    ( cd "bzip2-$BZIP2_VER" && make -j"$JOBS" CFLAGS="-O2 -fPIC -Wall" libbz2.a \
        && cp bzlib.h "$PREFIX/include/" && cp libbz2.a "$PREFIX/lib/" )
fi

echo "=== [3/5] xz/liblzma $XZ_VER ==="
if [ ! -f "$PREFIX/lib/liblzma.a" ]; then
    fetch "https://github.com/tukaani-project/xz/releases/download/v$XZ_VER/xz-$XZ_VER.tar.gz" "xz-$XZ_VER.tar.gz"
    rm -rf "xz-$XZ_VER" && tar xf "xz-$XZ_VER.tar.gz"
    ( cd "xz-$XZ_VER" && ./configure --prefix="$PREFIX" --disable-shared --enable-static \
        --disable-xz --disable-xzdec --disable-lzmadec --disable-lzmainfo \
        --disable-scripts --disable-doc --disable-nls && make -j"$JOBS" && make install )
fi

echo "=== [4/5] libdeflate $DEFLATE_VER ==="
if [ ! -f "$PREFIX/lib/libdeflate.a" ]; then
    fetch "https://github.com/ebiggers/libdeflate/archive/refs/tags/v$DEFLATE_VER.tar.gz" "libdeflate-$DEFLATE_VER.tar.gz"
    rm -rf "libdeflate-$DEFLATE_VER" && tar xf "libdeflate-$DEFLATE_VER.tar.gz"
    ( cd "libdeflate-$DEFLATE_VER" && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_INSTALL_PREFIX="$PREFIX" \
        && cmake --build build -j"$JOBS" && cmake --install build )
fi

echo "=== [5/5] htslib $HTSLIB_VER (static, libdeflate, no libcurl) ==="
if [ ! -f "$PREFIX/lib/libhts.a" ]; then
    fetch "https://github.com/samtools/htslib/releases/download/$HTSLIB_VER/htslib-$HTSLIB_VER.tar.bz2" "htslib-$HTSLIB_VER.tar.bz2"
    rm -rf "htslib-$HTSLIB_VER" && tar xf "htslib-$HTSLIB_VER.tar.bz2"
    ( cd "htslib-$HTSLIB_VER" && ./configure --prefix="$PREFIX" --disable-libcurl \
        --enable-libdeflate --disable-gcs --disable-s3 --disable-plugins \
        CPPFLAGS="-I$PREFIX/include" LDFLAGS="-L$PREFIX/lib" \
        && make -j"$JOBS" lib-static && make install )
fi

echo "=== linking static executable ==="
cd "$ROOT"
make STATIC=1 HTSLIB_DIR="$PREFIX"

echo
echo ">>> built: $ROOT/bin/ALLHiC_prune"
file "$ROOT/bin/ALLHiC_prune" 2>/dev/null || true
echo ">>> dependency prefix kept in $PREFIX (safe to delete after a successful build)"
