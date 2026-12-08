# syntax=docker/dockerfile:1.7
FROM mambaorg/micromamba:2.0.5 AS pb-cpg-runtime

ENV PATH=/opt/conda/bin:$PATH

RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      python=3.11.15 samtools=1.23.1 htslib=1.23.1 pb-cpg-tools=3.0.0 \
      libgcc=15.2.0 libdeflate=1.25 libcurl=8.23.0 liblzma=5.8.2 openssl=3.6.5 \
    && micromamba clean --all --yes

# Check that HTSlib can load the GCS protocol without cloud credentials.
RUN python - <<'PYTHON'
from ctypes import CDLL, POINTER, RTLD_GLOBAL, byref, c_char_p, c_int

hts = CDLL("/opt/conda/lib/libhts.so", mode=RTLD_GLOBAL)
schemes = (c_char_p * 64)()
count = c_int(len(schemes))
hts.hfile_list_schemes.argtypes = [c_char_p, POINTER(c_char_p), POINTER(c_int)]
hts.hfile_list_schemes.restype = c_int
assert hts.hfile_list_schemes(None, schemes, byref(count)) >= 0
assert b"gs" in schemes[:count.value], "HTSlib GCS support is unavailable"
PYTHON

FROM pb-cpg-runtime AS himito-builder

# Build the v1.1.3 source with the Rust version used by upstream Linux CI.
RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      rust=1.99.1 gxx_linux-64=14.2.0 cmake=3.31.8 make=4.4.1 \
      pkg-config=0.29.2 clang=19.1.7 libclang=19.1.7 zlib=1.3.2 liblzma-devel=5.8.2 \
    && micromamba clean --all --yes

ADD --checksum=sha256:d625025dae8b0057c11c472fc866ac762ea23d2facbbe9ded7955173399c91be --chmod=0644 \
    https://codeload.github.com/broadinstitute/Himito/tar.gz/fe0fc72c90f242964117205cdc2b13bd8b0985cf \
    /tmp/himito.tar.gz
RUN mkdir /tmp/himito \
    && tar -xzf /tmp/himito.tar.gz --strip-components=1 -C /tmp/himito \
    && micromamba run --name base bash -euc '\
      gcc_sysroot=$("$CC" -print-sysroot); \
      clang_resources=$(clang -print-resource-dir); \
      test -f "$gcc_sysroot/usr/include/stdlib.h"; \
      test -f "$clang_resources/include/stddef.h"; \
      test -f "$CONDA_PREFIX/include/openssl/ssl.h"; \
      export LIBCLANG_PATH="$CONDA_PREFIX/lib" \
             PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig" \
             OPENSSL_DIR="$CONDA_PREFIX" OPENSSL_NO_VENDOR=1 \
             BINDGEN_EXTRA_CLANG_ARGS="--sysroot=$gcc_sysroot -resource-dir=$clang_resources -isystem $CONDA_PREFIX/include" \
             RUSTFLAGS="-C linker=$CC -C link-arg=-Wl,-rpath,$CONDA_PREFIX/lib"; \
      cargo build --locked --release --manifest-path /tmp/himito/Cargo.toml --bin Himito'

FROM pb-cpg-runtime

COPY --from=himito-builder /tmp/himito/target/release/Himito /opt/conda/bin/Himito
RUN Himito --version
COPY --chmod=0755 pb_cpg_downsample.py /opt/pb-cpg-downsample/pb_cpg_downsample.py
COPY --chmod=0644 cpg_calls.py /opt/pb-cpg-downsample/cpg_calls.py
CMD ["python", "/opt/pb-cpg-downsample/pb_cpg_downsample.py", "--help"]
