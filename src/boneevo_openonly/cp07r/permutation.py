"""Pre-frozen sequential Monte Carlo rule for CP07-R null calibration."""

from __future__ import annotations


def sequential_decision(
    *,
    completed: int,
    exceedances: int,
    maximum_repetitions: int = 10000,
    futility_exceedances: int = 500,
) -> tuple[bool, str]:
    if completed < 0 or exceedances < 0 or exceedances > completed:
        raise ValueError("cp07r_sequential_counts_invalid")
    if maximum_repetitions <= 0 or futility_exceedances <= 0:
        raise ValueError("cp07r_sequential_rule_invalid")
    if exceedances >= futility_exceedances:
        return True, "FUTILITY_FINAL_10000_ADD_ONE_P_MUST_EXCEED_0_05"
    if completed >= maximum_repetitions:
        return True, "MAXIMUM_REPETITIONS_REACHED"
    return False, "CONTINUE"
