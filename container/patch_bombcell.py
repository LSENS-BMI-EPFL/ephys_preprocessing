"""
Patch Bombcell 0.89 at image build time (replaces the bind-mounted quality_metrics_patched.py of 2026).

Bug: in bombcell/quality_metrics.py (isolation distance / L-ratio), when no other unit passes the
NaN filter, `other_features` has 0 rows but the branch still runs, and reshaping / the Mahalanobis
loop fails. Fix: also require at least one row.

The build fails if the expected line is not found (e.g. after a Bombcell upgrade): check whether the
new version still needs the fix and update or drop this patch.
"""
import importlib.util
import sys
from pathlib import Path

OLD = """    if np.logical_and(
        np.any(~np.isnan(other_features_ind)),
        n_spikes > param["nChannelsIsoDist"] * n_pcs,
    ):
        other_features = np.reshape(other_features, (other_features.shape[0], -1))"""
NEW = """    if np.logical_and(
        np.any(~np.isnan(other_features_ind)),
        n_spikes > param["nChannelsIsoDist"] * n_pcs,
    ) and other_features.shape[0] > 0:  # patched (ephys_preprocessing): no other unit with features
        other_features = np.reshape(other_features, (other_features.shape[0], -1))"""

spec = importlib.util.find_spec("bombcell")  # locate without importing (import creates ~/.bombcell)
path = Path(next(iter(spec.submodule_search_locations))) / "quality_metrics.py"
text = path.read_text(encoding="utf-8")
if NEW in text:
    print(f"already patched: {path}")
    sys.exit(0)
if text.count(OLD) != 1:
    sys.exit(f"patch_bombcell: expected block found {text.count(OLD)} times in {path}; review the patch")
path.write_text(text.replace(OLD, NEW), encoding="utf-8", newline="\n")
print(f"patched {path}")
