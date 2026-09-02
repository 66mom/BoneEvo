from boneevo_openonly.cp07r.permutation import sequential_decision


def test_sequential_rule_stops_only_at_futility_or_maximum() -> None:
    assert sequential_decision(completed=9999, exceedances=499) == (False, "CONTINUE")
    stop, reason = sequential_decision(completed=1000, exceedances=500)
    assert stop is True and reason.startswith("FUTILITY_")
    assert sequential_decision(completed=10000, exceedances=499) == (
        True,
        "MAXIMUM_REPETITIONS_REACHED",
    )


def test_futility_threshold_proves_final_add_one_p_above_point_zero_five() -> None:
    assert (1 + 500) / (1 + 10000) > 0.05
