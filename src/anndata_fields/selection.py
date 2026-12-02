"""SELECT and SORT: base + outputs -> a new base re-indexed to a list of obs (or var) names: subset, reorder or repeat."""
import warnings

import pandas as pd
from anndata_fields import write_base


def write_selection(out, view, names, axis="obs", make_unique=False):
    """The view re-indexed to `names` along `axis`, written as a new base. Repeated names are an error unless
    `make_unique` (then anndata's `<axis>_names_make_unique`)."""
    names = pd.Index(names)
    if not len(names):
        raise ValueError(f"no {axis} names to select")
    if len(missing := names.difference(getattr(view, f"{axis}_names"))):
        raise KeyError(f"{len(missing)} {axis} names are not in the base, e.g. {list(missing[:3])}")
    if (dups := int(names.duplicated().sum())) and not make_unique:
        raise ValueError(f"{dups} {axis} names repeat; pass make_unique: true to rename them ({axis}_names_make_unique)")
    with warnings.catch_warnings():  # repeats only get here with make_unique, which renames them right below
        warnings.filterwarnings("ignore", r"(Observation|Variable) names are not unique", UserWarning)
        new = (view[names] if axis == "obs" else view[:, names]).to_memory()  # ponytail: in memory; write lazily for big data
    if make_unique:
        getattr(new, f"{axis}_names_make_unique")()
    return write_base(out, new)



def sorted_names(view, by):
    """The view's obs names ordered by the obs columns `by` (stable; categoricals in category order), so cells of a
    group end up next to each other."""
    if missing := [c for c in by if c not in view.obs.columns]:
        raise KeyError(f"obs columns {missing} are not in the base")
    return list(view.obs[list(by)].to_memory().sort_values(list(by), kind="stable").index)
