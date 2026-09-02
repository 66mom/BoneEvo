"""Post hoc integrity-corrected CP07-R analysis primitives.

This namespace is deliberately separate from :mod:`boneevo_openonly.cp07` so
the historical CP07 implementation and its immutable FAIL_GATE_C decision are
never overwritten.
"""

from .pipeline import run_outer_fold
from .target_bank import TargetBank, build_split_specs, build_target_bank

__all__ = ("TargetBank", "build_split_specs", "build_target_bank", "run_outer_fold")
