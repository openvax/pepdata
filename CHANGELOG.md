# Changelog

## 1.5.1

- Clean up IEDB assay helpers, package metadata, legacy Python 2 constructs, and
  core API/documentation formatting (converting remaining Sphinx RST roles and
  literal blocks to Markdown for MkDocs).
- Raise `KeyError` (instead of `AssertionError`) for unknown residue letters in
  `pepdata.amino_acid_alphabet.letter_to_index` and
  `peptide_to_short_amino_acid_names`.
- Fix inverted solvent-accessibility comment in
  `pepdata.amino_acid_properties`.

## 1.5.0

- Add `murphy8` and `murphy15` reduced amino acid alphabets and the `ALPHABETS`
  registry in `pepdata.reduced_alphabet` (#83).
- Bump `datacache` dependency to `>=1.38.0,<2.0.0`.
- Switch package metadata to SPDX license expression (`Apache-2.0`).

## 1.4.0

- Unify IEDB MHC-binding and T-cell assay table filtering and cache lifecycle
  helpers in `pepdata.iedb.common` (#63, #82).

## 1.3.10

Maintenance and hygiene release:

- Fix `pepdata.chou_fasman` (`alpha_helix_score`, `beta_sheet_score`,
  `turn_score`) to key residue dictionaries by one-letter amino acid codes
  (`"A"`–`"V"`) instead of integer alphabet indices, matching every other table
  in `pepdata`.
- Upgrade remaining `http://` IEDB download URLs in `pepdata.iedb.alleles` and
  `pepdata.iedb.tcell` to `https://`.
- Remove unused `mhc_class_series` lookup in `pepdata.iedb.tcell.load_dataframe`,
  fix the `df: pd.DataFrame` annotation on `pepdata.iedb.columns.get_mhc_assay`,
  replace the lambda preprocessor assignment in `pepdata.peptide_vectorizer`, and
  tighten `[tool.ruff.lint]` ignores to catch `F821`, `F841`, `E731`, `E722`, and
  `E721`.

## 1.3.9

- Load single-residue property tables from the shipped, cited
  `pepdata/matrices/amino_acid_properties.txt` instead of from re-typed copies
  in `pepdata/amino_acid_properties.py` (#66).
- Add `read_crasp_properties` and `crasp_properties` exposing all 36 CRASP
  tables keyed by their numbered header, e.g.
  `crasp_properties["34. Isoelectric point (Zimmerman et al., 1968)"]`.
- Keep the 11 existing property table names (`hydropathy`, `volume`, `polarity`,
  `pK_side_chain`, `prct_exposed_residues`, `hydrophilicity`,
  `accessible_surface_area`, `local_flexibility`,
  `accessible_surface_area_folded`, `refractivity`, `mass`) unchanged in value
  with literature citations.
- Raise `ValueError` instead of failing an `assert` in `parse_property_table`
  on malformed input.

## 1.3.8

- Read every shipped amino-acid pair table (BLOSUM30/50/62, PMBEC, and the three
  residue contact energy tables) with one parser:
  `pepdata.pairwise_table.read_pairwise_table` and `parse_pairwise_table` (#67).
  Malformed tables now raise `ValueError` instead of failing an `assert`.
- Keep `parse_blosum_table`, `read_pmbec_coefficients`, and
  `parse_interaction_table` as wrappers emitting `DeprecationWarning`;
  `read_pmbec_coefficients` no longer prints to stdout (its `verbose` argument
  is accepted and ignored).
- Accept tab-delimited tables and indented `#` comments; raise `ValueError` for
  multi-character header tokens, repeated row/column labels, header-only tables,
  invalid `amino_acid_order`, empty input, or unknown `key_type`.
- Preserve every public dictionary and matrix value identically to 1.3.7.

## 1.3.7

- Correct the shipped BLOSUM50 W-to-T substitution score from `-4` to the NCBI
  reference value `-3` (#59), restoring symmetry with T-to-W over the canonical
  amino-acid alphabet.

## 1.3.6

- Fix all-zero transforms after fitting already-reduced peptide sequences (#69).
  Transforms apply alphabet reduction once, preserve existing lowercase
  vocabularies and feature-column order (including legacy fitted vectorizers),
  and support standard pickle roundtrips.
