# Adding a New Model TO SuBMIT

The topology.py in SuBMIT toolkit consists of four core classes, which include the Preprocess, OpenSMOGXML, MergeTop, Table and Topology class. 
* Preprocess class takes the protein/nucleic acid object created by PDB_IO.py (with the structure information as input) and processes the data to be used for determining atom types or calculating bond lengths, bond angles, torsions, contacts etc.
* OpenSMOGXML class includes functions for writing the OpenSMOG XML file. 
* MergeTop class includes functions for merging topology files (.top and .xml) for homogenous or heterogenous multimeric systems.
* Table class includes functions for writing GROMACS tabulated potential files for energy functions that are not implemented by default in GROMACS.
* The Topology class includes a set of functions for writing different sections of the topology files (.top and .xml). For certain specfic models these functions cannot write specific sections to the GROMACS (.top) or OpenSMOG (.top and .xml) topology files. An example of such a model is the SOP/SOPSC model, briefly described below. To add new models to SuBMIT, the Topology class can be inherited from a new child class and each of its functions can be re-written based on model specific parameters. Below is an example guide on adding Maity-Reddy 2016 SOPSC model to SuBMIT. 

## Adding Maity-Reddy 2016 SOPSC Model. 
### Adding model preset argument (example --maity2016, --reddy2016 or --sopsc2016) in submit.py
Adding model preset argument (example --maity2016, --reddy2016 or --sopsc2016)
```
	parser.add_argument("--maity2016","--reddy2016","--sopsc2016",action="store_true",help="Maity & Reddy 2016 SOP-SC CA-CB. 10.1021/jacs.5b11300")'
```
### Setting up model specific coarse-graining and force-field parameters supported as input arguments in SuBMIT. (in submit.py)
Parameters such as level of coarse-graining, position of CG beads, force-constants, electrostatics, etc., are supported SuBMIT input argument and can be directly set. 

```
	if args.maity2016:
		CGlevel["prot"]=2 # CA + CB model 
		CGlevel["nucl"]=0 # no RNA/DNA support 
		CB_com=True       # CB bead at sidechain COM 
		bond_function=8   # use GROMACS tabulated bond potential 
		prot_contmap.cutoff=8.0     #use 8 A cutoff to calculate contact map 
		prot_contmap.type=2         #determine contact map from CG structure 
		prot_contmap.func=1         #Use LJ-6-12 contact
		prot_contmap.custom_pairs=True    #Use contact pair interaction strengths from user generated "interactions.pairs.dat"
		excl_rule=2                       #use arithmetic mean of exclusion volume radii  
		charge.CB=True                    #Add charge on CB (for non-native sequence-based electrostatics)
		CB_gly=True                       #Add CB for Glycine 
		fconst.Kb_prot=20.0*fconst.caltoj #Bond force constant 
		fconst.Kr_prot=1.0*fconst.caltoj  #Non-local repulsion constant
		cg_radii=True                     #custom CG bead radii from user generated "radii.dat" 
		charge.debye=True                 #Use Debye-Huckel potential
		charge.dielec=10                  #Dielctric constant of electrostatics
		charge.iconc=0.01		  #Monovalent ion concentration in M, for determining Debye-length
		charge.debye_temp=300	          #Temperature in K, for determining Debye-length
		CG_mass=True                      #custom CG bead mass from user generated "radii.dat" 
```
Additionally, model specific files such as radii.dat, interaction.pairs.dat, cgmass.dat can be stored in a directory (say reddy2016) inside the repository "models" directory. The ModelDir class in submit.py can be used to copy these files to the current working directory. 
```
	if args.maity2016:
		ModelDir("reddy2016/sopsc.radii.dat").copy2("radii.dat")
		ModelDir("reddy2016/sopsc.cgmass.dat").copy2("cgmass.dat")
		ModelDir("reddy2016/sopsc.btparams.dat").copy2("interactions.pairs.dat")
```
## Adding model class in topology.py
We first created a new class Reddy2016 as a child class of Topology. An object of class Reddy2017, will therefore include all the set of public methods (functions) and variables which are part of the Topology. If a given method or variable is re-defined in this class, then their definition in Reddy2016 will override the one from Topology.
```
Class Reddy2016(Topology): 
	""" code """ 
``` 
The SOP-SC model differs significantly when compared to other models in <br>
a)  Using a variant of finitely extensible nonlinear elastic (FENE) bonds, not implemented in GROMACS. <br>
b)  Having no angle or torsion potential. <br>
c)  Using a power 6 based repulsion potential. <br>
d)  Including additional local repulsion terms which "compensates" for missing angle/torsion terms. <br><br>

Equation below describes the SOP-SC Hamiltonian <br> 
<img width="591" height="250" alt="image" src="https://github.com/user-attachments/assets/92a5fd5f-2dba-4ea1-bbcc-064fdbdc407e" /> <br> 
In the above equation $K_b$ is the bond force constant, $A_0$ defines the width of the FENE bond potential, ,$K_{rep}$ is the strength of the local (angle) and non-local repulsion terms, $\epsilon_{bb}$ and $\epsilon_{bs}$ are the strengths of the attractive contact pair potential for backbone-backbone and backbone-sidechain beads. $\{epsilon}_{sc}$ is the [Betancourt-Thirumalai sidechain-sidechain pair potential](https://github.com/sglabncbs/submit/blob/main/models/reddy2016/sopsc.btparams.dat)). $K_B$ is the Boltzmann constant and T is the simulation temperature.<br> 

Table below lists the functions inherited from the Topology class.<br>
Function | Input Parameters | Description
-- | -- | --
__init__() | PDB data object, force constant object, CG level dictionary, number of molecule dictionary, contact map object, optional parameters | Initialized while creating the Topology object.
write_header() | Output file handler | Writes .top file header section.
write_footer() | Output file handler | Writes .top file footer section.
write_protein_atomtypes() / write_nucleicacid_atomtypes() | Output file handler, CG level, radius dictionary, sequence, preprocessed data object | Writes .top "atomtypes" section.
write_protein_nonbondparams() / write_nucleicacid_nonbondparams() | Output file handler, exclusion volume combination rule, preprocessed data object | Writes .top "nonbonded_params" and .xml "nonbond" section.
write_moleculetype() | Output file handler | Writes .top "moleculetype" section.
write_protein_atoms() / write_nucleicacid_atoms() | Output file handler, sequence, CG level, CG file name, include charge Boolean | Writes .top "atoms" section.
write_protein_bonds() / write_nucleicacid_bonds() | Output file handler, preprocessed data object, bond function type | Writes .top "bonds" section.
write_protein_angles() / write_nucleicacid_angles() | Output file handler, preprocessed data object | Writes .top "angles" section.
write_protein_dihedrals() / write_nucleicacid_dihedrals() | Output file handler, preprocessed data object | Writes .top "dihedrals" section.
write_protein_pairs() / write_nucleicacid_pairs() | Output file handler, preprocessed data object, exclusion volume combination rule, coulomb parameters | Writes .top "pairs" and .xml "contacts" section.
write_exclusions() | Output file handler, preprocessed data object | Writes .top "exclusions" section.
__next__() | None | Actions performed after writing files for one input PDB.
write_topfile() | Output top file name, exclusion volume combination rule, coulomb parameters, bond function, radius dictionary | Loops over PDB data, creates individual files, and calls the above functions in order.

<br>

