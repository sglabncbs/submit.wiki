# Guide fo Adding a New Model TO SuBMIT

The topology.py in SuBMIT toolkit consists of four core classes, which include the Preprocess, OpenSMOGXML, MergeTop, Table and Topology class. 
* Preprocess class takes the protein/nucleic acid object created by PDB_IO.py (with the structure information as input) and processes the data to be used for determining atom types or calculating bond lengths, bond angles, torsions, contacts etc.
* OpenSMOGXML class includes functions for writing the OpenSMOG XML file. 
* MergeTop class includes functions for merging topology files (.top and .xml) for homogenous or heterogenous multimeric systems.
* Table class includes functions for writing GROMACS tabulated potential files for energy functions that are not implemented by default in GROMACS.
* The Topology class includes a set of functions for writing different sections of the topology files (.top and .xml). For certain specfic models these functions cannot write specific sections to the GROMACS (.top) or OpenSMOG (.top and .xml) topology files. An example of such a model is the SOP/SOPSC model, briefly described below. To add new models to SuBMIT, the Topology class can be inherited from a new child class and each of its functions can be re-written based on model specific parameters. Below is an example guide on adding Maity-Reddy 2016 SOPSC model to SuBMIT. 

