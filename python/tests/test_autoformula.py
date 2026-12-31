"""`model_formula` and `model_data`: the analysis model a specification implies, as the R twin
builds it.

The R twin derives its mixed model from the specification, while the Python `power_mixed` used to
fit one model written into its source. These are ports of the R functions. The formula strings
below are the R twin's, as `deparse(model_formula(spec, structure))` writes them for the shipped
examples, and tools/parity/formula_cross.py checks every example and parity case against R
itself, the modelling columns included.
"""
import math, os, sys, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from pilotr import load_spec, model_formula, pilotr_example, simulate

# R 4.6.1, pilotr from this checkout: maximal, zcp and intercepts for each shipped example.
_R_FORMULAS = {
    "beta_proportion": [".y ~ grp"] * 3,
    "between_2group_gaussian": [".y ~ grp"] * 3,
    "crossed_mixed_rt": [
        ".y ~ cond + (1 + cond | subject) + (1 + cond | item)",
        ".y ~ cond + (1 + cond || subject) + (1 + cond || item)",
        ".y ~ cond + (1 | subject) + (1 | item)"],
    "nested_clusters": [".y ~ cond + (1 | subject) + (1 | item) + (1 | site)"] * 3,
    "ordinal_likert_between": [".y ~ grp"] * 3,
    "partial_crossing": [".y ~ cond + (1 | subject) + (1 | item)"] * 3,
    "poisson_counts_between": [".y ~ grp"] * 3,
    "reading_time_continuous": [
        ".y ~ SyntaxPC + CoherencePC + age + cond + SyntaxPC_age + CoherencePC_age + cond_age + "
        "(1 + SyntaxPC + CoherencePC || subject) + (1 | item)"] * 2 + [
        ".y ~ SyntaxPC + CoherencePC + age + cond + SyntaxPC_age + CoherencePC_age + cond_age + "
        "(1 | subject) + (1 | item)"],
}


@pytest.mark.parametrize("name", sorted(_R_FORMULAS))
def test_each_example_has_the_r_twins_formula_under_each_structure(name):
    spec = pilotr_example(name)
    got = [model_formula(spec, s) for s in ("maximal", "zcp", "intercepts")]
    assert got == _R_FORMULAS[name]
    assert model_formula(spec) == _R_FORMULAS[name][0]


def test_a_flag_decides_whether_a_group_is_correlated_as_in_the_r_twin():
    spec = load_spec(pilotr_example("crossed_mixed_rt"))
    spec["spec_version"] = "0.3"  # the version that introduced `correlated`
    for entry in spec["random"].values():
        del entry["correlations"]
    spec["random"]["subject"]["correlated"] = False
    spec["random"]["item"]["correlated"] = True
    assert model_formula(spec) == ".y ~ cond + (1 + cond || subject) + (1 + cond | item)"
    del spec["random"]["subject"]["correlated"]
    assert model_formula(spec) == ".y ~ cond + (1 + cond || subject) + (1 + cond | item)"


def test_a_random_slope_on_an_interaction_takes_its_product_column():
    spec = load_spec(pilotr_example("reading_time_continuous"))
    spec["spec_version"] = "0.3"  # the version that introduced interaction random slopes
    spec["random"]["item"]["slopes"] = {"cond:age": 0.02}
    assert model_formula(spec).endswith("(1 + SyntaxPC + CoherencePC || subject) + "
                                        "(1 + cond_age || item)")


# Column names as R 4.6.2 writes them in a formula, deparse(as.name(n), backtick = TRUE). It quotes
# the names that make.names() changes: those with other signs than letters, digits, full stops and
# underscores, those that start with a digit, an underscore or a full stop and a digit, and the
# reserved words. Letters beyond ASCII count as letters.
_R_NAMES = {
    **{n: n for n in ("freq", "a.b", "a_b", ".a", "._a", "...", "..1", "T", "x2", "return",
                      "condición", "é", "中", "β", "ª", "Ⅰ", "a٠")},
    **{n: "`%s`" % n for n in (
        "I(x^2)", "log-freq", "word freq", "cond2-1", "1st", ".2way", "_a", " a", 'a"b', "x²",
        "·a", "a\u0301", "if", "else", "repeat", "while", "function", "for", "next", "break",
        "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_",
        "in")},
    "scale(`x`)": "`scale(\\`x\\`)`", "a\\b": "`a\\\\b`", "a\nb": "`a\\nb`", "a\tb": "`a\\tb`",
}


def _with_names(cond="cond", freq="freq", site="site"):
    """A design with an interaction, a random slope and an extra grouping factor, so named."""
    key = "%s:%s" % (cond, freq)
    return {
        "spec_version": "0.3", "name": "named", "seed": 21,
        "units": {"subject": {"n": 8}, "item": {"n": 6}},
        "factors": [{"name": "condition", "levels": ["a", "b"],
                     "contrasts": {cond: [-0.5, 0.5]}, "vary_within": ["subject", "item"]}],
        "predictors": [{"name": freq, "varies_by": "item"}],
        "fixed": {"intercept": 1, "coefficients": {cond: 0.6, freq: 0.3, key: 0.2}},
        "random": {"subject": {"intercept_sd": 0.4, "slopes": {cond: 0.3}},
                   "item": {"intercept_sd": 0.2},
                   site: {"intercept_sd": 0.3, "over": "subject", "n": 4}},
        "response": {"family": "gaussian", "name": "y", "sigma": 1},
    }


@pytest.mark.parametrize("name", sorted(_R_NAMES))
def test_a_name_that_is_not_syntactic_in_r_is_quoted_as_r_quotes_it(name):
    # The R twin wrote every name as it stood, so lmer() computed a column named 'I(x^2)' from x
    # and read 'log-freq' as a difference. Both twins now quote such names, and no others.
    spec = _with_names(freq=name)
    del spec["random"]
    spec["fixed"]["coefficients"] = {name: 1}
    assert model_formula(spec) == ".y ~ " + _R_NAMES[name]


def test_every_part_of_the_formula_is_quoted_under_each_structure():
    spec = _with_names("cond2-1", "log-freq", "test site")
    fixed = ".y ~ `cond2-1` + `log-freq` + `cond2-1_log-freq` + "
    assert model_formula(spec) == model_formula(spec, "zcp") == (
        fixed + "(1 + `cond2-1` || subject) + (1 | item) + (1 | `test site`)")
    assert model_formula(spec, "intercepts") == (
        fixed + "(1 | subject) + (1 | item) + (1 | `test site`)")


def test_power_mixed_takes_columns_under_any_name():
    pytest.importorskip("statsmodels")
    from pilotr import power_mixed
    odd = power_mixed(_with_names("cond2-1", "I(x^2)", "test site"), n_sims=2)["effects"]
    plain = power_mixed(_with_names(), n_sims=2)["effects"]
    assert list(odd) == ["cond2-1", "I(x^2)", "cond2-1_I(x^2)"]
    # The variance components are ordered by name, which can move the last digits.
    assert [e["mean_estimate"] for e in odd.values()] == pytest.approx(
        [e["mean_estimate"] for e in plain.values()], rel=1e-6)


def test_a_specification_without_any_term_is_refused_in_the_r_twins_words():
    # The R twin wrote ".y ~ " and stopped on it with a parse error until it took this refusal.
    spec = load_spec(pilotr_example("between_2group_gaussian"))
    spec["fixed"]["coefficients"] = {}
    for structure in ("maximal", "zcp", "intercepts"):
        with pytest.raises(ValueError) as caught:
            model_formula(spec, structure)
        assert str(caught.value) == ("this specification has no fixed coefficients and no random "
                                     "effects, so it implies no model to fit")
    with pytest.raises(ValueError, match="structure must be 'maximal', 'zcp' or 'intercepts'"):
        model_formula(pilotr_example("crossed_mixed_rt"), "uncorrelated")


# ---- model_data ---------------------------------------------------------------------------


@pytest.fixture
def pd():
    return pytest.importorskip("pandas")


def test_model_data_adds_the_columns_in_the_r_twins_order(pd):
    from pilotr import model_data
    spec = pilotr_example("reading_time_continuous")
    d = model_data(spec, simulate(spec))
    # The column names and order R's model_data() gives the same data.
    assert list(d.columns) == [
        "subject", "item", "narration", "SyntaxPC", "CoherencePC", "age",
        "reading_time_per_word", ".y", "cond", "SyntaxPC_age", "CoherencePC_age", "cond_age"]
    # A lognormal response is analysed on the log scale, where its coefficients are.
    assert d[".y"].tolist() == [math.log(v) for v in d["reading_time_per_word"]]
    assert set(d["cond"]) == {-0.5, 0.5}
    # Products are taken in the key's order, as R's Reduce() takes them.
    assert d["cond_age"].tolist() == [c * a for c, a in zip(d["cond"], d["age"])]


def test_model_data_logs_a_shifted_response_after_removing_the_shift(pd):
    from pilotr import model_data
    spec = pilotr_example("crossed_mixed_rt")
    data = simulate(spec)
    d = model_data(spec, data)
    assert d[".y"].tolist() == [math.log(v - 200) for v in data.column("RT")]


def test_a_contrast_named_after_its_own_factor_leaves_no_later_column_empty(pd):
    # Every factor's level index is read before any contrast column is written. Written first, a
    # contrast named after its factor replaces the labels, and the factor's second contrast then
    # matches nothing. The R twin's model_data() left that column NA in every row until it took
    # the same rule.
    from pilotr import model_data
    spec = {
        "name": "own", "seed": 2,
        "units": {"subject": {"n": 4}, "item": {"n": 3}},
        "factors": [{"name": "cond", "levels": ["a", "b", "c"],
                     "contrasts": {"cond": [-1, 0, 1], "cond2": [1, -2, 1]},
                     "vary_within": ["subject", "item"]}],
        "fixed": {"intercept": 0, "coefficients": {"cond": 0.3, "cond2": 0.1}},
        "random": {"subject": {"intercept_sd": 0.5}},
        "response": {"family": "gaussian", "name": "y", "sigma": 1},
    }
    data = simulate(spec)
    d = model_data(spec, data)
    assert list(d.columns) == ["subject", "item", "cond", "y", ".y", "cond2"]
    position = {"a": 0, "b": 1, "c": 2}
    labels = data.column("cond")
    assert d["cond"].tolist() == [[-1.0, 0.0, 1.0][position[v]] for v in labels]
    assert d["cond2"].tolist() == [[1.0, -2.0, 1.0][position[v]] for v in labels]


def _labelled(levels):
    return {
        "spec_version": "0.3", "name": "labels", "seed": 4, "units": {"subject": {"n": 3}},
        "factors": [{"name": "f", "levels": levels, "contrasts": {"u": [-0.5, 0.5]},
                     "vary_within": ["subject"]}],
        "fixed": {"intercept": 0, "coefficients": {"u": 1}}, "random": {},
        "response": {"family": "gaussian", "name": "y", "sigma": 1},
    }


@pytest.mark.parametrize("levels", [
    ["1", "2"], ["0.5", "1"], ["10", "2.5"], ["TRUE", "FALSE"], ["True", "False"],
    ["true", "false"], ["100000", "0.1"], ["-1", "1e-05"], ["1.0", "2.0"], ["01", "02"],
    ["1.50", "2.50"], ["+1", "-1"], ["1e3", "1E4"], [".5", "1."], [" 1", " 2"], ["inf", "0"],
    ["0.3333333333333333", "0.6666666666666666"], ["1234567890123456", "1234567890123457"]])
def test_model_data_matches_labels_that_a_csv_file_gave_back_as_numbers(pd, levels, tmp_path):
    # pandas reads a column of labels such as '1' and '2' as numbers, and 'TRUE' and 'FALSE' as
    # booleans, and R's read.csv() also reads 'T' and 'F'. None matched its level, and every
    # contrast column was nan without a warning. The R twin's test-core.R holds the same labels.
    from pilotr import model_data
    spec = _labelled(levels)
    path = str(tmp_path / "sim.csv")
    simulate(spec).to_csv(path)
    d = pd.read_csv(path)
    assert not isinstance(d["f"][0], str)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        assert model_data(spec, d)["u"].tolist() == [-0.5, 0.5] * 3
    # A missing label turns whole numbers into floats, and stays missing.
    d["f"] = d["f"].astype(object).where(d.index != 1)
    if levels == ["1", "2"]:
        d["f"] = d["f"].astype(float)
    u = model_data(spec, d)["u"].tolist()
    assert math.isnan(u[1])
    assert u[:1] + u[2:] == [-0.5, -0.5, 0.5, -0.5, 0.5]


@pytest.mark.parametrize("levels", [
    ["TRUE", "FALSE"], ["True", "False"], ["true", "false"], ["T", "F"], ["tRUE", "fALSE"]])
def test_model_data_matches_a_boolean_in_every_spelling_that_r_or_pandas_reads(pd, levels):
    from pilotr import model_data
    spec = _labelled(levels)
    d = pd.DataFrame(simulate(spec).rows)
    d["f"] = [True, False] * 3
    assert model_data(spec, d)["u"].tolist() == [-0.5, 0.5] * 3


def test_model_data_warns_when_no_value_of_a_column_is_a_level(pd):
    from pilotr import model_data
    # Where two levels are the same number, the one with the number's own text takes it.
    spec = _labelled(["1.0", "1"])
    d = pd.DataFrame(simulate(spec).rows)
    d["f"] = 1.0
    assert model_data(spec, d)["u"].tolist() == [0.5] * 6
    spec = _labelled(["a", "b"])
    d = pd.DataFrame(simulate(spec).rows)
    for values in ([7], [True], ["A"], ["A", None], ["A", math.nan]):
        d["f"] = (values * 6)[:6]
        with pytest.warns(UserWarning) as caught:
            u = model_data(spec, d)["u"]
        assert [str(w.message) for w in caught] == [
            "model_data(): no value of the column 'f' is a level of that factor ('a' and 'b'), so "
            "its contrast columns are missing in every row. If the data come from a file, read the "
            "column as text."]
        assert os.path.basename(caught[0].filename) == os.path.basename(__file__)
        assert all(math.isnan(v) for v in u)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        d["f"] = ["a", "b", "c"] * 2
        u = model_data(spec, d)["u"].tolist()
        model_data(spec, d[:0])
    assert u[:2] == u[3:5] == [-0.5, 0.5]
    assert math.isnan(u[2]) and math.isnan(u[5])


@pytest.mark.parametrize("label", ["None", "NA", "null", "n/a"])
def test_model_data_warns_about_a_level_that_pandas_read_as_missing(pd, label, tmp_path):
    # The rows of a level called 'None' lost their contrasts without a word. R's read.csv() does the
    # same with 'NA' alone, for which the R twin's test-core.R holds the same case.
    from pilotr import model_data
    spec = _labelled([label, "word"])
    path = str(tmp_path / "sim.csv")
    simulate(spec).to_csv(path)
    read = pd.read_csv(path)
    if label == "None" and "None" in set(read["f"]):
        pytest.skip("pandas before 2.0 reads 'None' as text")
    with pytest.warns(UserWarning) as caught:
        u = model_data(spec, read)["u"].tolist()
    assert [str(w.message) for w in caught] == [
        "model_data(): the column 'f' has missing values and lacks the level '%s' of that factor, "
        "so its contrast columns are missing in those rows. If the data come from a file, the "
        "label may have been read as a missing value, which pandas.read_csv does with 'NA', "
        "'None', 'null' and others. Read the file with keep_default_na=False and na_values=[''] "
        "to keep it." % label]
    assert os.path.basename(caught[0].filename) == os.path.basename(__file__)
    assert u[1::2] == [0.5] * 3 and all(math.isnan(v) for v in u[::2])
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        kept = pd.read_csv(path, keep_default_na=False, na_values=[""])
        assert model_data(spec, kept)["u"].tolist() == [-0.5, 0.5] * 3


def test_model_data_says_nothing_of_a_level_that_a_part_of_the_data_lacks(pd):
    # Missing values beside every level, or a level that a part of the data lacks, say nothing about
    # the reader. Several levels are named together.
    from pilotr import model_data
    spec = _labelled(["a", "b"])
    spec["factors"][0].update(levels=["a", "b", "c"], contrasts={"u": [-0.5, 0.5, 0]})
    d = pd.DataFrame(simulate(spec).rows)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        model_data(spec, d[d["f"] != "b"])
        some = d.copy()
        some.loc[0, "f"] = None
        assert math.isnan(model_data(spec, some)["u"][0])
    d["f"] = [v if v == "a" else None for v in d["f"]]
    with pytest.warns(UserWarning, match="lacks the levels 'b' and 'c' of that factor"):
        model_data(spec, d)


def test_model_data_warns_about_a_file_that_holds_only_the_level_read_as_missing(pd, tmp_path):
    # The rows of the level 'NA' alone come back as a column of missing values. The advice for a
    # column without a level, to read it as text, would not mend that.
    from pilotr import model_data
    spec = _labelled(["NA", "word"])
    path = str(tmp_path / "sim.csv")
    d = pd.DataFrame(simulate(spec).rows)
    d[d["f"] == "NA"].to_csv(path, index=False)
    with pytest.warns(UserWarning) as caught:
        model_data(spec, pd.read_csv(path))
    assert len(caught) == 1
    assert "has missing values and lacks the levels 'NA' and 'word' of" in str(caught[0].message)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        kept = pd.read_csv(path, keep_default_na=False, na_values=[""])
        assert model_data(spec, kept)["u"].tolist() == [-0.5] * 3
        model_data(spec, d[:0])


def test_model_data_takes_a_data_frame_and_leaves_it_as_it_was(pd):
    from pilotr import model_data
    spec = pilotr_example("crossed_mixed_rt")
    data = simulate(spec)
    frame = pd.DataFrame(data.rows, columns=data.columns)
    before = frame.copy()
    d = model_data(spec, frame)
    assert d.equals(model_data(spec, data))
    assert frame.equals(before)
    with pytest.raises(TypeError, match="pilotr Dataset or a pandas DataFrame"):
        model_data(spec, data.rows)
