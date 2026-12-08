# syntax=docker/dockerfile:1.7
FROM mambaorg/micromamba:2.0.5 AS builder

RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      gxx_linux-64=14.2.0 zlib=1.3.2 \
    && micromamba clean --all --yes

COPY reduce.cpp /tmp/reduce.cpp
RUN micromamba run --name base bash -euc '\
      "${CXX:?Conda C++ compiler is unavailable}" -std=c++17 -O3 \
        -static-libstdc++ -static-libgcc -I/opt/conda/include -L/opt/conda/lib \
        -Wl,-rpath,/opt/conda/lib /tmp/reduce.cpp -o /tmp/cpg_statistics_reduce -lz'

FROM mambaorg/micromamba:2.0.5

ENV PATH=/opt/conda/bin:/usr/local/bin:/usr/bin:/bin
ENV PYTHONUNBUFFERED=1
RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      python=3.11.15 htslib=1.22.1 zlib=1.3.2 curl=8.23.0 \
    && micromamba clean --all --yes

# Verify the GCS plugin without making a request or using cloud credentials.
RUN python3 - <<'PY'
from ctypes import CDLL, POINTER, RTLD_GLOBAL, byref, c_char_p, c_int

hts = CDLL("/opt/conda/lib/libhts.so", mode=RTLD_GLOBAL)
schemes = (c_char_p * 64)()
count = c_int(len(schemes))
hts.hfile_list_schemes.argtypes = [c_char_p, POINTER(c_char_p), POINTER(c_int)]
hts.hfile_list_schemes.restype = c_int
assert hts.hfile_list_schemes(None, schemes, byref(count)) >= 0
assert b"gs" in schemes[:count.value], "HTSlib GCS support is unavailable"
PY

COPY --chmod=0755 stage.py /opt/cpg-statistics/stage.py
COPY --from=builder /tmp/cpg_statistics_reduce /opt/conda/bin/cpg_statistics_reduce
CMD ["python3", "/opt/cpg-statistics/stage.py", "--help"]
