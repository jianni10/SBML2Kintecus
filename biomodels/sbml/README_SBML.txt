sbml/ - the original SBML files the packs were converted from
================================================================================================
1,063 files, BIOMD0000000001.xml ... BIOMD0000001080.xml: every curated BioModels entry in this release
that is an SBML model. The other 9 of the 1,072 entries (BIOMD0000001066-1071, 1073, 1074, 1076) are
machine-learning models (ONNX files and Dockerfiles), not SBML, and have no pack; FINAL_RESULTS_TABLE
lists them.

These are the files the converter read to build the packs. They are not edited: the 181 that were also
downloaded as full BioModels entry folders are byte-for-byte identical to the SBML in those folders.
SBML levels/versions: L2V1 133, L2V3 54, L2V4 763, L2V5 1, L3V1 104, L3V2 8.

Uses for checking:
  * Rebuild a pack from its SBML and compare it with the released one:
        python sbml2kintpack\sbml2kintpack.py sbml\BIOMD0000000010.xml --out my_rebuild
    The duration, sampling, switches, accuracy and deck variant come from
    sbml2kintpack\release_settings.csv, so a SUCCESS pack is rebuilt as released
    (converter\CONVERTER_CHECK_20261214.txt: 1,042 identical, 16 rerun in Kintecus).
  * Re-make a reference time course with libRoadRunner (pip install libroadrunner) to check a file in
    references\ independently of this release.
  * Open a model in any SBML tool (COPASI, Tellurium, ...) to compare with Kintecus yourself.
