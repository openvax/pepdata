# Copyright (c) 2014-2018. Mount Sinai School of Medicine
#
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

"""
Reduced amino acid alphabet mappings.

Includes groupings from Peterson, Kondev, et al. ("Reduced amino acid alphabets
improve the sensitivity...",
http://www.rpgroup.caltech.edu/publications/Peterson2008.pdf) and Murphy /
VISCOSE reduced alphabets.
"""


def dict_from_list(groups):
    """
    Build a reduced-alphabet dictionary mapping each residue to its group's first letter.

    Parameters
    ----------
    groups : sequence of str
        Each string lists the one-letter amino acid codes belonging to one
        equivalence class; the first character is used as the representative.

    Returns
    -------
    dict of str to str
        Mapping from each residue letter to its representative letter.
    """
    aa_to_group = {}
    for group in groups:
        for c in group:
            aa_to_group[c] = group[0]
    return aa_to_group


gbmr4 = dict_from_list(["ADKERNTSQ", "YFLIVMCWH", "G", "P"])

sdm12 = dict_from_list([
    "A", "D", "KER", "N", "TSQ", "YF", "LIVM", "C", "W", "H", "G", "P"
])

hsdm17 = dict_from_list([
    "A", "D", "KE", "R", "N", "T", "S", "Q", "Y",
    "F", "LIV", "M", "C", "W", "H", "G", "P"
])

# Other alphabets from
# http://bio.math-inf.uni-greifswald.de/viscose/html/alphabets.html

# hydrophilic vs. hydrophobic
hp2 = dict_from_list(["AGTSNQDEHRKP", "CMFILVWY"])

# Murphy reduced alphabets (groupings derived from murphy10 splits/merges)
murphy8 = dict_from_list([
    "LVIM", "C", "AG", "STP", "FYW", "EDNQ", "KR", "H"
])

murphy10 = dict_from_list([
    "LVIM", "C", "A", "G", "ST", "P", "FYW", "EDNQ", "KR", "H"
])

murphy15 = dict_from_list([
    "LIV", "M", "C", "A", "G", "S", "T", "P", "FY", "W", "ED", "NQ", "K", "R", "H"
])

alex6 = dict_from_list(["C", "G", "P", "FYW", "AVILM", "STNQRHKDE"])

aromatic2 = dict_from_list(["FHWY", "ADKERNTSQLIVMCGP"])

hp_vs_aromatic = dict_from_list(["H", "CMILV", "FWY", "ADKERNTSQGP"])

ALPHABETS = {
    "gbmr4": gbmr4,
    "sdm12": sdm12,
    "hsdm17": hsdm17,
    "hp2": hp2,
    "murphy8": murphy8,
    "murphy10": murphy10,
    "murphy15": murphy15,
    "alex6": alex6,
    "aromatic2": aromatic2,
    "hp_vs_aromatic": hp_vs_aromatic,
}
