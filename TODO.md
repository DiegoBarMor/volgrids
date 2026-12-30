# TODO

<!-- ----------------------------------------------------------------------- -->
## General
* Add annotations, docstrings and overall cleaning
* remove the dependency to `gridData` in `grid_io.py`
    * use the [mrcfile](https://mrcfile.readthedocs.io/en/stable/) library directly for handling MRC/CCP4 files.
    * DX parser (read) could be manually implemented.
* refactor some of the inheritance in SMIF classes (specially for HBonds).
* further improve the calls to `AppMain.load_configs`?


<!-- ----------------------------------------------------------------------- -->
## VOLGRIDS
* add possibility to just load a box from a grid file (instead of loading the whole grid just to access the box).
* replace `OUT_WARNING_NPOINTS` with a better alternative.
* generalize the usage of the `-c` flag (for customizing configurations) in all modes.
* implement: raise an error if a format file is opened with the wrong function
* add tests for parameters being directly passed to the App classes (instead of parsing the CLI arguments)
* check if the implementation of the `OUT_OVERWRITE_OK` flag is user-convenient
* deal somehow with using a wrong comment char inside a config file


<!-- ----------------------------------------------------------------------- -->
## SMIFFER
* toy system `O3'` atom from `ribose_gua_no_h` should also have a hba smif.
* validate the INI headers when parsing a user's provided chem table
* RNDS trimming could be removed. instead of it, a post-processing with a similar (and probably better) effect could be done with SMIF segmentation.
* change the ligand example to one that uses both HBACCEPTORS, HBDONORS and NAMES_HBD_FIXED
* document the .chem tables
* check if there's a bug in the peptide bond N of the test toy system peptide_no_h
* add tests for apbs
* add tests for -r flag
    * -r flag is never being considered for trimming; sometimes it's good to consider it, sometimes it's better to not. control the behaviour with a config
* add possibility for treshold i.e. removing low value points (treshold of 0.5 already can reduce CMAP sizes by 90%)
* check whether the trimmer can still be saved when no smifs are calculated.
* MDAnalysis struggles when parsing certain PQR files e.g. when coordinates are large number so that there is no space in between the columns.
* improve rotations in the cavity finder (rotate the structure instead of the occupancy grid)
* add ADE GUA URA CYT as nucleotide synonyms


<!-- ----------------------------------------------------------------------- -->
## VGTools
* allow segmentation from/to formats different than BIN (via conversions).
* add missing vgtools tests.
* check what happens if performing "fix_cmap" operation when cmap input and output are the same file
* implement the fixing operation directy on "packing", to ensure that packed frames have the same resolution (add flag to override this behavior)
* when editing a CMAP file (be it converting it or performing an operation on it), one should be able to specify the key of the relevant grid (instead of `Grid.load` arbitrarily deciding to take the first key it finds in the CMAP header)
* bypass the "large grid" warning when processing an existing large grid with VGTools.
* add tests for BIN format and for "segment".
* let "vgtools summary" receive multiple input files.
* when performing "vgtools summary" on a CMAP, it would be nice to limit the amount of grids summarized.


<!-- ----------------------------------------------------------------------- -->
## SMUtils
* refactor rnapolis into reusing molsimple System, instead of re-parsing the PDB files during `res_nobp` and `res_nostk`.
* check why `DEBUG_CHEMTABLE_LIGAND` config isn't being taken into account
* reimplement automatic script generation for visualizing pockets in VMD (pocket-sphere mode)
* trimming as a post-processing operation?


<!-- ----------------------------------------------------------------------- -->
## Config
* add `-e` flag to edit the current configs
* add `-r` flag to reset to default configs


<!-- ----------------------------------------------------------------------- -->
