"""Private sequence-score API; alignment-free TopHits never escape this module.

Domain discovery, stochastic sampling and null2 correction are retained.
Unused optimal-accuracy alignments are omitted. Once stochastic null2 is
available, isolated-domain rescoring needs only rolling rows. Otherwise
the fast SSE path reuses forward storage and one backward row to compute
null2 expectations. Strict scores and full alignments remain available for
regression comparisons.
"""

import ctypes
from importlib.metadata import version
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIRECTORY = HERE / "bin/hmm"
if version("pyhmmer") != "0.12.3":
    raise RuntimeError("the owned HMM backend requires pyhmmer 0.12.3")
# Load the owned libraries before importing PyHMMER. Their upstream SONAMEs
# let the binding reuse these exact libraries without replacing site-packages.
_easel = ctypes.CDLL(str(DIRECTORY / "liblibeasel.so"), mode=ctypes.RTLD_GLOBAL)
_hmmer = ctypes.CDLL(str(DIRECTORY / "liblibhmmer.so"), mode=ctypes.RTLD_GLOBAL)
import pyhmmer  # noqa: E402  Load the private backend first.

_binding = ctypes.CDLL(pyhmmer.plan7.__file__)
if (
    ctypes.cast(_binding.p7_Pipeline, ctypes.c_void_p).value
    != ctypes.cast(_hmmer.p7_Pipeline, ctypes.c_void_p).value
):
    raise RuntimeError(
        "import hmm_backend before pyhmmer; a different HMM library is already loaded"
    )
_set_score_only = _hmmer.rb_hmm_score_only
_set_score_only.argtypes = [ctypes.c_int]
_set_score_only.restype = ctypes.c_int


def search_scores(pipeline, hmm, block, full_alignments=False, strict=False):
    """Return names, bit scores and reporting flags. Restore thread state even on errors."""
    previous = _set_score_only(0 if full_alignments else (1 if strict else 2))
    try:
        hits = pipeline.search_hmm(hmm, block)
        return [(hit.name, hit.score, bool(hit.reported)) for hit in hits]
    finally:
        _set_score_only(previous)
