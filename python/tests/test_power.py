"""The two-group backend, `power`, its coefficient lookup and how `power_mixed` reads a null effect.

`power` t-tests every row, and that test holds its level only with one row per subject and no
shared cluster. It used to accept any Gaussian design with a two-level between factor, and report
power for a test that did not hold its level. Each refusal below is byte-identical to the R
twin's, which tools/parity/validate_cross.py checks.
"""
import math, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

pytest.importorskip("scipy")  # power() t-tests with scipy, and imports it before anything else

from pilotr import power, power_curve, power_mixed


def _one_row_per_subject(n=40, effect=0.5):
    """A two-group Gaussian design with one row per subject, the design the t-test analyses."""
    return {
        "spec_version": "0.3", "name": "tg", "seed": 11,
        "units": {"subject": {"n": n}},
        "factors": [{"name": "group", "levels": ["a", "b"],
                     "contrasts": {"effect": [-0.5, 0.5]}, "between": "subject"}],
        "fixed": {"intercept": 0, "coefficients": {"effect": effect}},
        "random": {},
        "response": {"family": "gaussian", "name": "y", "sigma": 1, "round": 4},
    }


def _correlated_rows(what):
    return ("power_design() in R and power() in Python t-test every row as an independent "
            "observation, which is valid only when each subject contributes one row and no rows "
            "share a cluster. This design has %s, so its rows are correlated and the t-test would "
            "overstate power and understate Type M. Use power_mixed() in the R package, which "
            "fits the model the specification implies." % what)


def _refusal(fn):
    with pytest.raises(NotImplementedError) as caught:
        fn()
    return str(caught.value)


def test_a_design_crossed_with_items_is_refused():
    # 30 subjects by 20 items with no true effect. Analysed row by row, 105 of 200 replicates
    # were significant, against 16 for a t-test of the subject means on the same data.
    spec = _one_row_per_subject(n=30, effect=0.0)
    spec["units"]["item"] = {"n": 20}
    spec["random"] = {"subject": {"intercept_sd": 1}, "item": {"intercept_sd": 0.3}}
    assert _refusal(lambda: power(spec, n_sims=2)) == _correlated_rows("an item unit")
    # power_curve() runs the same check at its first grid point.
    assert (_refusal(lambda: power_curve(spec, subject_ns=[20, 40], n_sims=2))
            == _correlated_rows("an item unit"))


def test_subjects_nested_in_sites_are_refused_and_the_grouping_factor_is_named():
    # One row per subject, but the rows of a site share its effect: 0.200 under the null.
    spec = _one_row_per_subject(n=120, effect=0.0)
    spec["random"] = {"site": {"intercept_sd": 0.5, "over": "subject", "n": 12}}
    assert (_refusal(lambda: power(spec, n_sims=2))
            == _correlated_rows("the grouping factor 'site'"))


def test_a_within_factor_is_refused_and_named():
    spec = _one_row_per_subject()
    spec["factors"].append({"name": "block", "levels": ["x", "y"],
                            "contrasts": {"blk": [-0.5, 0.5]}, "vary_within": "subject"})
    assert (_refusal(lambda: power(spec, n_sims=2))
            == _correlated_rows("the within factor 'block'"))


def test_predictors_and_by_subject_random_effects_keep_one_row_per_subject():
    spec = _one_row_per_subject()
    spec["random"] = {"subject": {"intercept_sd": 0.5}}
    spec["predictors"] = [{"name": "age", "varies_by": "subject", "mean": 0, "sd": 1},
                          {"name": "noise", "varies_by": "observation", "mean": 0, "sd": 1}]
    spec["fixed"]["coefficients"]["age"] = 0.2
    r = power(spec, n_sims=20)
    assert r["true_effect"] == 0.5
    assert 0.0 <= r["power"] <= 1.0


def test_designs_the_backend_never_covered_keep_their_messages():
    counts = _one_row_per_subject()
    counts["response"] = {"family": "poisson", "name": "count"}
    assert (_refusal(lambda: power(counts, n_sims=2))
            == "The power backend currently handles only the gaussian two-group design.")
    three = _one_row_per_subject()
    three["factors"][0]["levels"] = ["a", "b", "c"]
    three["factors"][0]["contrasts"] = {"effect": [-1, 0, 1]}
    assert (_refusal(lambda: power(three, n_sims=2))
            == "The power backend expects exactly one 2-level between factor.")


def test_a_level_of_the_between_factor_with_fewer_than_two_subjects_is_refused():
    # Subject u of N takes the second level when u > N / 2, so that level holds N // 2. With one
    # subject at each level, power() returned a power of 0, since scipy answers a group without
    # variance with a nan p-value, while the R twin stopped in t.test(). With one subject in all it
    # raised StatisticsError. With three, the pooled variance rests on one degree of freedom. Both
    # twins refuse any N below 4 in these words, the minimum the no-code app already asks for.
    refusal = "The power backend needs at least 2 subjects at each level of the between factor."
    for n in (1, 2, 3):
        with pytest.raises(ValueError) as caught:
            power(_one_row_per_subject(n=n), n_sims=2)
        assert str(caught.value) == refusal, n
    # power_curve() runs power() at each grid point, so a grid starting below 4 is refused too.
    with pytest.raises(ValueError, match="at least 2 subjects at each level"):
        power_curve(_one_row_per_subject(), subject_ns=[2, 40], n_sims=2)
    assert 0.0 <= power(_one_row_per_subject(n=4), n_sims=2)["power"] <= 1.0


def test_a_specification_with_no_coefficient_for_the_contrast_has_a_true_effect_of_0():
    # `"coefficients": {}` is a valid way to write a null design. power() raised KeyError.
    spec = _one_row_per_subject()
    spec["fixed"]["coefficients"] = {}
    r = power(spec, n_sims=20)
    assert r["true_effect"] == 0
    assert math.isnan(r["type_s"])
    assert math.isnan(r["type_m"])
    assert 0.0 <= r["power"] <= 1.0


def _true_effect(coefficients, predictor=None, contrasts=None):
    spec = _one_row_per_subject()
    spec["factors"][0]["contrasts"] = contrasts or {"grp": [-0.5, 0.5]}
    if predictor:
        spec["predictors"] = [dict(predictor, varies_by="subject")]
    spec["fixed"]["coefficients"] = coefficients
    return power(spec, n_sims=1)["true_effect"]


def test_the_true_effect_takes_in_every_coefficient_on_the_factor_at_the_predictors_means():
    # true_effect was the first contrast's coefficient alone. An interaction with a predictor whose
    # mean is not 0 was left out, so a design whose true difference is 0.2 was given one of -0.2
    # and a Type S error of 1, and an effect on a second contrast was given a true value of 0. The
    # R twin's test-power-design.R holds the same designs and values, in hexadecimal so that both
    # halves have to return one double.
    age = {"name": "age", "mean": 40, "sd": 10}
    two = {"c1": [-0.5, 0.5], "c2": [0, 1]}
    x = {"name": "x", "mean": 1.3, "sd": 0.7}
    assert _true_effect({"grp": -0.2, "age": 0.01, "grp:age": 0.01}, age) == 0.2
    assert _true_effect({"grp": 0.2, "age": 0.01, "age:grp": 0.01}, age) == float.fromhex(
        "0x1.3333333333334p-1")
    assert _true_effect({"c1": 0, "c2": 0.8}, contrasts=two) == 0.8
    assert _true_effect({"c1": 0.3, "c1:c2": 0.8}, contrasts=two) == 0.7
    # A predictor's mean is 0 unless the specification gives it, and a uniform one's is halfway.
    assert _true_effect({"grp": 0.3, "grp:x": 5}, {"name": "x"}) == 0.3
    assert _true_effect({"grp:x": 0.3}, {"name": "x", "dist": "uniform", "min": 2.1,
                                         "max": 7.3}) == 1.41
    # A key that repeats a predictor takes the mean of its power, not the power of its mean: here
    # 1.3^2 + 0.7^2 = 2.18, then 0.4 (1.3^3 + 3 * 1.3 * 0.7^2) = 1.6432 and, for the uniform one,
    # 0.4 (2.6^4 - 1.1^4) / (4 * 3.7) = 1.1955.
    assert _true_effect({"grp:x:x": 1}, x) == 2.18
    assert _true_effect({"x:grp:x:x": 0.4}, x) == float.fromhex("0x1.a4a8c154c9860p+0")
    assert _true_effect({"x:grp:x:x": 0.4}, {"name": "x", "dist": "uniform", "min": -1.1,
                                             "max": 2.6}) == float.fromhex("0x1.320c49ba5e356p+0")


def test_coefficients_that_cancel_give_a_true_effect_of_zero_without_a_rounding_residue():
    # The sum could come out as 5.6e-17 where the terms cancel. Type S was then 0.5 and Type M about
    # 1.3e16, in place of the nan of a null effect. The R twin's test-power-design.R holds the same
    # designs.
    x = {"name": "x", "mean": 3, "sd": 1}
    spec = _one_row_per_subject(n=40)
    spec["predictors"] = [dict(x, varies_by="subject")]
    spec["fixed"]["coefficients"] = {"effect": -0.3, "x": 0.1, "effect:x": 0.1}
    r = power(spec, n_sims=100)
    assert r["n_significant"] > 0
    assert r["true_effect"] == 0
    assert math.isnan(r["type_s"]) and math.isnan(r["type_m"])
    assert _true_effect({"grp": -0.3, "grp:x": 0.1}, x, {"grp": [0.1, 0.7]}) == 0
    one = [0, 1]
    assert _true_effect({"c1": 0.1, "c2": 0.2, "c3": -0.3},
                        contrasts={"c1": one, "c2": one, "c3": one}) == 0
    # A small difference is no residue, and neither is one that the contrast gives or one beside a
    # large coefficient that does not involve the factor.
    assert _true_effect({"grp": -0.3, "grp:x": 0.1 + 1e-13}, x) == pytest.approx(3e-13, rel=0.01)
    assert _true_effect({"grp": 0.4}, contrasts={"grp": [1, 1 + 1e-12]}) == pytest.approx(
        4e-13, rel=0.01)
    assert _true_effect({"grp": 1e-20}) == 1e-20
    assert _true_effect({"grp": 1e-9, "x": 1e9}, x) == 1e-9


def test_the_estimates_of_an_interacting_factor_average_its_true_effect():
    spec = _one_row_per_subject()
    spec["predictors"] = [{"name": "age", "varies_by": "subject", "mean": 40, "sd": 10}]
    spec["fixed"]["coefficients"] = {"effect": -0.2, "age": 0.01, "effect:age": 0.01}
    r = power(spec, n_sims=100)
    assert abs(r["mean_estimate"] - r["true_effect"]) < 0.12
    assert r["type_s"] < 0.5


def test_a_replicate_without_spread_in_either_group_counts():
    # With a response in whole units and few subjects, a replicate in which each group has one
    # value is near certain over hundreds of runs. The R twin stopped on it, and every replicate
    # was lost. Its test-power-design.R holds the same design and values.
    spec = _one_row_per_subject(n=8, effect=0.7)
    spec["seed"] = 1
    spec["fixed"]["intercept"] = 4
    spec["response"].update(sigma=0.6, round=0)
    r = power(spec, n_sims=300)
    assert r["n_significant"] == 88
    assert r["type_m"] == pytest.approx(1.712662, rel=1e-6)
    greater = power(spec, n_sims=300, alternative="greater")
    assert greater["n_significant"] == 128
    assert greater["type_m"] == pytest.approx(1.590402, rel=1e-6)
    assert power(spec, n_sims=300, alternative="less")["n_significant"] == 0

    # Two groups with one value each: the difference is certain, and no difference is not
    # significant. scipy called the second one significant for some values and group sizes, when
    # the two means differed in their last digit.
    same = _one_row_per_subject(n=15, effect=0)
    same["fixed"]["intercept"] = 4.1
    same["response"].update(sigma=0.005, round=1)
    assert power(same, n_sims=4)["power"] == 0
    same["fixed"]["coefficients"]["effect"] = 0.3
    assert [power(same, n_sims=4, alternative=a)["power"]
            for a in ("two.sided", "greater", "less")] == [1, 1, 0]


def test_power_mixed_tests_a_null_effect_written_as_a_coefficient_of_0():
    # power_mixed() fits the model the specification implies, whose fixed part holds the
    # coefficients the specification lists, as in the R twin. A contrast without a coefficient is
    # not in the model, so a null effect to test is written as a coefficient of 0, and a
    # specification without coefficients has no effect to test. Up to 0.3 the model was `yv ~ cc`
    # whatever the specification listed, and `{}` tested the contrast with a true effect of 0.
    pytest.importorskip("statsmodels")
    pytest.importorskip("pandas")
    spec = {
        "name": "null", "seed": 3,
        "units": {"subject": {"n": 10}, "item": {"n": 6}},
        "factors": [{"name": "cond", "levels": ["a", "b"],
                     "contrasts": {"cond": [-0.5, 0.5]}, "vary_within": ["subject", "item"]}],
        "fixed": {"intercept": 6, "coefficients": {"cond": 0}},
        "random": {"subject": {"intercept_sd": 0.12}, "item": {"intercept_sd": 0.08}},
        "response": {"family": "gaussian", "name": "y", "sigma": 0.3},
    }
    r = power_mixed(spec, n_sims=2)["effects"]["cond"]
    assert r["true_effect"] == 0
    assert math.isnan(r["type_s"])
    assert math.isnan(r["type_m"])
    spec["fixed"]["coefficients"] = {}
    with pytest.raises(ValueError, match="no fixed coefficients to test"):
        power_mixed(spec, n_sims=2)


def test_power_validates_the_specification_once(monkeypatch):
    # The replicates simulate through _simulate(), which skips validation, where each of them used
    # to validate the specification again.
    module = sys.modules["pilotr.simulate"]  # the attribute pilotr.simulate is the function
    real = module.validate_spec
    calls = []

    def counting(*args, **kwargs):
        calls.append(1)
        return real(*args, **kwargs)

    monkeypatch.setattr(module, "validate_spec", counting)
    power(_one_row_per_subject(), n_sims=10)
    assert len(calls) == 1
