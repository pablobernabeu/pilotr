"""The analysis model a design specification implies: its modelling data and its formula.

`model_data` adds to a simulated data set the columns the model reads, and `model_formula`
writes the model as the R package writes it, term for term, in lme4's notation. `power_mixed`
fits the model the two describe, so it analyses every coefficient and every declared random
effect.

Interactions ``"a:b"`` become product columns named ``"a_b"``. Categorical factors become their
numeric contrast columns. The response is logged for the lognormal families, whose coefficients
are on the log scale. The formula strings are identical to the R package's, and so are the
contrast and product columns, bit for bit.
"""

from __future__ import annotations
import math, numbers, re, unicodedata, warnings
from .simulate import Dataset, _as_spec
from .validate import _name_list

# The random-effects structures of model_formula(), named as in the R twin, whose default is the
# first.
_STRUCTURES = ("maximal", "zcp", "intercepts")

# The families whose coefficients are on the log scale of the response, which model_data() logs.
_LOG_FAMILIES = ("lognormal", "shifted_lognormal")

# Raised when a specification has neither a coefficient nor a random effect, word for word as the
# R twin's model_formula() stops. Without the refusal, the formula would read ".y ~ " with nothing
# after it, which as.formula() cannot parse.
_NO_MODEL =("this specification has no fixed coefficients and no random effects, so it implies "
             "no model to fit")


# The words R's parser keeps for itself, which make.names() changes.
_R_RESERVED = frozenset((
    "if", "else", "repeat", "while", "function", "for", "next", "break", "in", "TRUE", "FALSE",
    "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_", "NA_complex_"))

# How R writes a backslash, a backtick, a line break and a tab between backticks.
_R_ESCAPES = str.maketrans({"\\": "\\\\", "`": "\\`", "\n": "\\n", "\r": "\\r", "\t": "\\t"})


def _us(key):
    """The analysis column of a coefficient or slope key: ``"a:b"`` becomes ``"a_b"``."""
    return key.replace(":", "_")


def _is_letter(c):
    """Whether R's make.names() takes the character for a letter.

    Beyond ASCII, those are the letters, the letter numbers such as a Roman numeral and the digits
    of other scripts. On Linux, R asks the C library, which can also count the vowel signs that
    combine with a letter, as in Devanagari. A name with one may then be quoted here and not in R,
    which leaves the model as it is.
    """
    if c.isascii():
        return c.isalpha()
    category = unicodedata.category(c)
    return category.startswith("L") or category in ("Nl", "Nd")


def _quoted(name):
    """A column's name as a formula holds it, in backticks unless it is syntactic in R.

    A specification asks only that its names be non-blank and different, and R reads a column
    named ``I(x^2)`` or ``log-freq`` as an expression unless it is quoted. The names quoted are
    those that make.names() changes, as in the R twin's ``.quoted()``.
    """
    syntactic = (name not in _R_RESERVED and (name[0] == "." or _is_letter(name[0]))
                 and not (name[0] == "." and name[1:2].isascii() and name[1:2].isdigit())
                 and all(c in "._0123456789" or _is_letter(c) for c in name))
    return name if syntactic else "`%s`" % name.translate(_R_ESCAPES)


def _interaction_keys(spec):
    """Every interaction key the model needs a product column for.

    These are the keys of the fixed coefficients and of every grouping factor's random slopes that
    contain ``":"``, de-duplicated in first-seen order, as ``.interaction_keys()`` in the R twin
    takes them. A random slope on an interaction needs its column as much as a coefficient does.
    """
    keys = list(spec["fixed"]["coefficients"])
    for entry in (spec.get("random") or {}).values():
        keys += list(entry.get("slopes") or {})
    out = []
    for k in keys:
        if ":" in k and k not in out:
            out.append(k)
    return out


def _re_correlated(entry):
    """Whether a grouping factor's random effects are correlated, by the R twin's rule.

    An explicit ``correlated`` decides. Without it, the effects are correlated when the entry
    gives ``correlations``, which is when the simulator draws them correlated.
    """
    flag = entry.get("correlated")
    if flag is not None:
        return flag is True
    return bool(entry.get("correlations"))


def _model_terms(spec, structure="maximal"):
    """The terms of the model a validated specification implies.

    Returns ``(fixed, groups)``. `fixed` lists the analysis columns of the coefficients, in the
    specification's order. `groups` holds one ``(name, slopes, bar)`` triple per grouping factor,
    in the specification's order, where `slopes` lists the analysis columns of its random slopes
    and `bar` is ``"|"`` or ``"||"``, as `model_formula` writes them.
    """
    fixed = [_us(k) for k in spec["fixed"]["coefficients"]]
    groups = []
    for g, entry in (spec.get("random") or {}).items():
        slopes = ([] if structure == "intercepts"
                  else [_us(k) for k in (entry.get("slopes") or {})])
        # `|` only where the process correlates the terms, as in the R twin. The two simpler
        # structures estimate no correlation, and a group left with its intercept alone takes `|`,
        # since lme4 refuses `(1 || g)`.
        if structure == "maximal":
            bar = "||" if entry.get("slopes") and not _re_correlated(entry) else "|"
        else:
            bar = "||" if slopes else "|"
        groups.append((g, slopes, bar))
    return fixed, groups


def model_formula(spec, structure="maximal"):
    """The lme4 formula a specification implies, as the R package's ``model_formula()`` writes it.

    The formula's response is ``.y``, the column `model_data` adds. Each coefficient is a fixed
    term, an interaction ``"a:b"`` as its product column ``a_b``. Each grouping factor has a random
    intercept and the random slopes the specification declares.

    The three structures are the usual steps of a rule that simplifies a model when its fit is
    singular or fails to converge (Matuschek et al., 2017, doi:10.1016/j.jml.2017.01.001). Barr et
    al. (2013, doi:10.1016/j.jml.2012.11.001) recommend the maximal structure and suggest dropping
    its correlations when it fails to converge. ``"maximal"`` has every random slope the
    specification declares, correlated with the intercept where the specification correlates them,
    and uncorrelated (``||``) where it does not. ``"zcp"``, the zero-correlation-parameter model,
    keeps those slopes and writes ``||`` for every grouping factor with a slope. A grouping factor
    without slopes keeps ``(1 | g)``, since lme4 refuses ``(1 || g)``. ``"intercepts"`` keeps a
    random intercept for each grouping factor and drops every slope. The R package's
    ``power_mixed()`` takes these names as the rungs of such a rule, which this package does not
    simulate.

    A column whose name is not a syntactic R name, such as ``log-freq`` or ``I(x^2)``, is written in
    backticks, so that lme4 reads the column of that name.

    The string is the R package's, character for character. ``power_mixed`` fits the
    ``"maximal"`` model, with each random effect as an independent variance component.

    Parameters
    ----------
    spec : dict, str or os.PathLike
        A design specification (dict or path to a JSON file). It is validated first, strictly, so
        an unrecognised field is an error, even in a dict that `load_spec` read leniently.
    structure : {"maximal", "zcp", "intercepts"}, optional
        The random-effects structure (default ``"maximal"``).

    Returns
    -------
    str
        The formula, such as ``".y ~ cond + (1 + cond | subject) + (1 + cond | item)"``.

    Raises
    ------
    ValueError
        If `structure` is not one of the three names, or if the specification has neither a
        coefficient nor a random effect, so that the formula would have no terms. The R package
        refuses such a specification with the same message.
    """
    if structure not in _STRUCTURES:
        raise ValueError("structure must be 'maximal', 'zcp' or 'intercepts'")
    fixed, groups = _model_terms(_as_spec(spec), structure)
    terms = [_quoted(c) for c in fixed]
    terms += ["(%s %s %s)" % (" + ".join(["1"] + [_quoted(c) for c in slopes]), bar, _quoted(g))
              for g, slopes, bar in groups]
    if not terms:
        raise ValueError(_NO_MODEL)
    return ".y ~ " + " + ".join(terms)


def _log(x):
    """R's log() of one double: -inf at 0 and nan below it, where math.log() raises.

    math.log() and R's log() call the platform's C library, which on Linux is the same one, so the
    two give the same double there. NumPy's log may take a vectorised path of its own.
    """
    if x > 0:
        return math.log(x)
    return -math.inf if x == 0 else math.nan


# A label that R and pandas both read as a number, in the C locale's notation.
_NUMBER = re.compile(r"[ \t]*[+-]?(([0-9]+\.?[0-9]*|\.[0-9]+)(e[+-]?[0-9]+)?|inf(inity)?)[ \t]*",
                     re.ASCII | re.IGNORECASE)

# The warning for a factor's column without a single one of its levels, word for word the R twin's.
_NO_LEVEL = (
    "model_data(): no value of the column '%s' is a level of that factor (%s), so its contrast "
    "columns are missing in every row. If the data come from a file, read the column as text.")


# The warning for a level that a file's reader may have turned into missing values. The R twin names
# read.csv(), which does so with 'NA' alone.
_LOST_LEVEL = (
    "model_data(): the column '%s' has missing values and lacks the level%s %s of that factor, so "
    "its contrast columns are missing in those rows. If the data come from a file, the label may "
    "have been read as a missing value, which pandas.read_csv does with 'NA', 'None', 'null' and "
    "others. Read the file with keep_default_na=False and na_values=[''] to keep it.")


def _level_index(levels):
    """A function giving a label's index among `levels`, or None for one missing or unknown.

    The levels are text, but labels can come back from a CSV file as numbers or booleans. They are
    then matched by one rule in both twins. The label's own text comes first, as R writes it, with
    up to 15 significant digits or as TRUE and FALSE. Next, a boolean matches a level in any of the
    spellings that R or pandas reads as one, which are T, F and true and false in any case. A
    number matches a level that is the same number, such as ``"01"`` for 1, and pandas can read
    one a rounding error off, so two numbers alike to 15 digits match too. Mirrors
    ``.level_index()`` in autoformula.R.
    """
    position, booleans, exact, rounded = {}, {}, {}, {}
    for i, level in enumerate(levels):
        position[level] = i
        if level in ("T", "F") or level.lower() in ("true", "false"):
            booleans.setdefault(level[0] in "Tt", i)
        if _NUMBER.fullmatch(level):
            exact.setdefault(float(level), i)
            rounded.setdefault("%.15g" % float(level), i)

    def index(value):
        if isinstance(value, str):
            return position.get(value)
        if str(value) in ("True", "False"):
            truth = str(value) == "True"
            return position.get("TRUE" if truth else "FALSE", booleans.get(truth))
        if isinstance(value, numbers.Real) and value == value:
            text = str(int(value)) if isinstance(value, numbers.Integral) else "%.15g" % value
            return position.get(text, exact.get(float(value), rounded.get("%.15g" % value)))
        return None

    return index


def model_data(spec, dataset):
    """The modelling data for a simulated data set, as the R package's ``model_data()`` builds it.

    Three kinds of column are added to the data, in this order. ``.y`` is the analysis response:
    ``log(y)`` for the ``lognormal`` family, ``log(y - shift)`` for ``shifted_lognormal`` and the
    response itself for every other family. Each factor's contrast columns follow, read from its
    labels. Every factor's level index is taken before any contrast column is written, since a
    contrast column may carry its own factor's name and then replaces the labels. Last comes one
    product column per interaction key among the coefficients and the random slopes, ``a_b`` for
    ``"a:b"``, the product of its parts taken from left to right.

    A column that already exists is replaced where it stands, and a new one goes at the end, as in
    the R package. The contrast and product columns equal the R package's bit for bit, given the
    same data. ``.y`` passes through the C library's ``log()``, which can differ in the last place
    between R and Python on Windows.

    Parameters
    ----------
    spec : dict, str or os.PathLike
        A design specification (dict or path to a JSON file). It is validated first, strictly, so
        an unrecognised field is an error, even in a dict that `load_spec` read leniently.
    dataset : Dataset or pandas.DataFrame
        A data set simulated from `spec`, as `simulate` returns it, or a DataFrame with its columns.
        A DataFrame is copied, so the one given is left as it was. Labels that `pandas.read_csv`
        turned into numbers or booleans, such as ``1`` for ``"1"`` or ``"01"``, are matched to
        their levels. A column without a single level of its factor draws a warning, since the
        contrast columns are then ``nan`` in every row. So does a column with missing values that
        lacks one of the levels, since `pandas.read_csv` reads levels called ``"NA"``, ``"None"``
        or ``"null"``, among others, as missing. With ``keep_default_na=False`` and
        ``na_values=[""]``, it keeps them.

    Returns
    -------
    pandas.DataFrame
        The data with the ``.y``, contrast and product columns that `model_formula` reads.

    Raises
    ------
    TypeError
        If `dataset` is neither a Dataset nor a DataFrame.

    Notes
    -----
    Requires `pandas`, from the `mixed` extra.
    """
    return _model_data(_as_spec(spec), dataset)


def _model_data(spec, dataset):
    """`model_data` for a specification already validated and normalised, as in the replicates."""
    import pandas as pd

    if isinstance(dataset, Dataset):
        d = pd.DataFrame(dataset.rows, columns=dataset.columns)
    elif isinstance(dataset, pd.DataFrame):
        d = dataset.copy()
    else:
        raise TypeError("dataset must be a pilotr Dataset or a pandas DataFrame")
    resp = spec["response"]
    y = d[resp["name"]]
    if resp["family"] in _LOG_FAMILIES:
        shift = resp.get("shift", 0.0)
        d[".y"] = [_log(float(v) - shift) for v in y]
    else:
        d[".y"] = [float(v) for v in y]
    # The level index of every factor first, then the columns. Writing a contrast column named
    # after its own factor replaces the labels that the factor's later columns are matched against.
    factors = spec["factors"]
    index = []
    for f in factors:
        idx = list(map(_level_index(f["levels"]), d[f["name"]]))
        missing = d[f["name"]].isna()
        if all(i is None for i in idx) and not missing.all():
            warnings.warn(_NO_LEVEL % (f["name"], _name_list(["'%s'" % v for v in f["levels"]])),
                          UserWarning, stacklevel=3)
        else:
            # A column of missing values alone can hold the rows of a level such as 'None'. One that
            # lacks a level without holding missing values, as a part of the data can, draws no
            # warning, and neither does one that has missing values and every level.
            seen = set(idx)
            absent = ["'%s'" % v for i, v in enumerate(f["levels"]) if i not in seen]
            if absent and missing.any():
                warnings.warn(_LOST_LEVEL % (f["name"], "s" if len(absent) > 1 else "",
                                             _name_list(absent)), UserWarning, stacklevel=3)
        index.append(idx)
    for f, idx in zip(factors, index):
        for col, values in f["contrasts"].items():
            d[col] = [math.nan if i is None else float(values[i]) for i in idx]
    # A left fold, ((a * b) * c), as R's Reduce(`*`, ...) takes it. Each product of two doubles is
    # correctly rounded, so the two twins agree bit for bit.
    for key in _interaction_keys(spec):
        parts = key.split(":")
        product = d[parts[0]].to_numpy(dtype=float)
        for p in parts[1:]:
            product = product * d[p].to_numpy(dtype=float)
        d[_us(key)] = product
    return d
