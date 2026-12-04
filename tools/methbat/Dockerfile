# syntax=docker/dockerfile:1.7
FROM mambaorg/micromamba:1.5.3 AS weighted-profiler-builder

RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      gxx_linux-64=14.2.0 zlib=1.3.1 \
    && micromamba clean --all --yes

COPY methbat_weighted_profile.cpp /tmp/methbat_weighted_profile.cpp
RUN micromamba run --name base bash -euc '\
      "${CXX:?Conda C++ compiler is unavailable}" -std=c++17 -O3 \
        -static-libstdc++ -static-libgcc \
        -I/opt/conda/include -L/opt/conda/lib -Wl,-rpath,/opt/conda/lib \
        /tmp/methbat_weighted_profile.cpp -o /tmp/methbat_weighted_profile -lz'

FROM mambaorg/micromamba:1.5.3

ENV PATH=/opt/conda/bin:/usr/local/bin:/usr/bin:/bin
RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      python=3.11.13 htslib=1.22.1 zlib=1.3.1 google-cloud-sdk=583.0.0 \
    && micromamba clean --all --yes

# Check the installed htslib can load the gs:// scheme without using a cloud account.
RUN python3 - <<'PYTHON'
from ctypes import CDLL, POINTER, RTLD_GLOBAL, byref, c_char_p, c_int

hts = CDLL("/opt/conda/lib/libhts.so", mode=RTLD_GLOBAL)
schemes = (c_char_p * 64)()
count = c_int(len(schemes))
hts.hfile_list_schemes.argtypes = [c_char_p, POINTER(c_char_p), POINTER(c_int)]
hts.hfile_list_schemes.restype = c_int
assert hts.hfile_list_schemes(None, schemes, byref(count)) >= 0
assert b"gs" in schemes[:count.value], "HTSlib GCS support is unavailable"
PYTHON

# PacBio's Linux x86_64 release, verified before extraction.
ADD --checksum=sha256:442e91524236d42d139d4e129ed643076d5fafa545d01b65d34a2c53cf3c3683 --chmod=0644 \
    https://github.com/PacificBiosciences/MethBat/releases/download/v1.2.0/methbat-v1.2.0-x86_64-unknown-linux-gnu.tar.gz \
    /tmp/methbat.tar.gz
RUN tar -xzf /tmp/methbat.tar.gz --strip-components=1 -C /opt/conda/bin \
      methbat-v1.2.0-x86_64-unknown-linux-gnu/methbat \
    && test "$(methbat --version)" = "methbat 1.2.0-7a582da"

COPY --chmod=0755 methbat_prepare_pileups.py methbat_compare_methods.py /opt/conda/bin/
COPY --from=weighted-profiler-builder /tmp/methbat_weighted_profile /opt/conda/bin/
CMD ["bash"]
