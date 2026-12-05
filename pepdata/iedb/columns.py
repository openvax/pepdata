# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Helpers for resolving two-level column names in IEDB assay tables."""

from __future__ import annotations

from collections.abc import Sequence

import pandas as pd


def find(
    df: pd.DataFrame,
    group_candidates: Sequence[str],
    column_candidates: Sequence[str],
) -> pd.Series | None:
    """
    Find a two-level column matching any combination of group and column candidates.

    Motivation: the format for IEDB MHC ligand CSV exports used to have:

    ```python
    epitope_key = ("Epitope", "Description")
    mhc_allele_key = ("MHC", "Allele Name")
    mhc_class_key = ("MHC", "MHC allele class")
    mhc_assay_key = ("Assay", "Method/Technique")
    ```

    Current exports use:

    ```python
    epitope_key = ("Epitope", "Name")
    mhc_allele_key = ("MHC Restriction", "Name")
    mhc_class_key = ("MHC Restriction", "Class")
    mhc_assay_key = ("Assay", "Method")
    ```

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame with 2-tuple MultiIndex columns.
    group_candidates : sequence of str
        Case-insensitive substrings matched against the first column level.
    column_candidates : sequence of str
        Case-insensitive substrings matched against the second column level.

    Returns
    -------
    pandas.Series or None
        The shortest matching column, or ``None`` if no column matches.

    Raises
    ------
    ValueError
        If any column label in ``df`` is not a 2-tuple.
    """
    lowered_groups = [s.lower() for s in group_candidates]
    lowered_columns = [s.lower() for s in column_candidates]

    column_pairs: list[tuple[str, str]] = []
    for pair in df.columns:
        if not isinstance(pair, tuple) or len(pair) != 2:
            raise ValueError(
                f"Expected 2-tuple MultiIndex columns in IEDB table, got {pair!r}"
            )
        group, col = pair
        column_pairs.append((group, col))

    possible_matches: list[tuple[str, str]] = []
    for a in lowered_groups:
        for b in lowered_columns:
            for group, col in column_pairs:
                if a in group.lower() and b in col.lower():
                    possible_matches.append((group, col))

    if not possible_matches:
        return None
    # Return the shortest matching column label.
    best = min(possible_matches, key=lambda p: len(p[0]) + len(p[1]))
    return df[best]


MHC_GROUP_CANDIDATES: tuple[str, ...] = ("MHC", "MHC Restriction")
EPITOPE_GROUP_CANDIDATES: tuple[str, ...] = ("Epitope",)
ASSAY_GROUP_CANDIDATES: tuple[str, ...] = ("Assay",)
HOST_GROUP_CANDIDATES: tuple[str, ...] = ("Host",)


def get_mhc_allele(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = MHC_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Allele", "Allele name", "Name"),
) -> pd.Series | None:
    """Return the MHC allele name column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_mhc_class(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = MHC_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Class", "MHC allele class"),
) -> pd.Series | None:
    """Return the MHC class column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_name(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Name", "Description"),
) -> pd.Series | None:
    """Return the epitope sequence/name column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_type(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Object Type", "Type"),
) -> pd.Series | None:
    """Return the epitope object type column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_modifications(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Modified Residue(s)",),
) -> pd.Series | None:
    """Return the epitope modified-residues column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_IRI(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Epitope IRI",),
) -> pd.Series | None:
    """Return the epitope IRI column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_source_molecule(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Source Molecule",),
) -> pd.Series | None:
    """Return the epitope source molecule column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_source_molecule_iri(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Source Molecule IRI",),
) -> pd.Series | None:
    """Return the epitope source molecule IRI column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_source_organism(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Source Organism",),
) -> pd.Series | None:
    """Return the epitope source organism column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_epitope_source_organism_iri(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = EPITOPE_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Source Organism IRI",),
) -> pd.Series | None:
    """Return the epitope source organism IRI column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_assay_method(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = ASSAY_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Method", "Method/Technique"),
) -> pd.Series | None:
    """Return the assay method column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_assay_response_measured(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = ASSAY_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Response measured",),
) -> pd.Series | None:
    """Return the assay response measured column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_assay_units(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = ASSAY_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Units",),
) -> pd.Series | None:
    """Return the assay measurement units column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_assay_qualitative(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = ASSAY_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Qualitative Measurement",),
) -> pd.Series | None:
    """Return the assay qualitative measurement column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_assay_num_tested(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = ASSAY_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Number of Subjects Tested",),
) -> pd.Series | None:
    """Return the number-of-subjects-tested column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_assay_num_responded(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = ASSAY_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Number of Subjects Responded",),
) -> pd.Series | None:
    """Return the number-of-subjects-responded column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)


def get_host_name(
    df: pd.DataFrame,
    group_candidates: Sequence[str] = HOST_GROUP_CANDIDATES,
    column_candidates: Sequence[str] = ("Name",),
) -> pd.Series | None:
    """Return the host organism name column from an IEDB DataFrame, or ``None``."""
    return find(df, group_candidates, column_candidates)
