# Adding a New Model TO SuBMIT

The topology.py in SuBMIT toolkit consists of four core classes, which include the Preprocess, OpenSMOGXML, MergeTop, Table and Topology class. 
* Preprocess class takes the protein/nucleic acid object created by PDB_IO.py (with the structure information as input) and processes the data to be used for determining atom types or calculating bond lengths, bond angles, torsions, contacts etc.
* OpenSMOGXML class includes methods for writing the OpenSMOG XML file. 
* MergeTop class includes methods for merging topology files (.top and .xml) for homogenous or heterogenous multimeric systems.
* Table class includes methodss for writing GROMACS tabulated potential files for energy methods that are not implemented by default in GROMACS.
* The Topology class includes a set of methods for writing different sections of the topology files (.top and .xml). For certain specfic models these methods cannot write specific sections to the GROMACS (.top) or OpenSMOG (.top and .xml) topology files. An example of such a model is the SOP/SOPSC model, briefly described below. To add new models to SuBMIT, the Topology class can be inherited from a new child class and each of its methods can be re-written based on model specific parameters. Below is an example guide on adding Maity-Reddy 2016 SOPSC model to SuBMIT. 

## Adding Maity-Reddy 2016 SOPSC Model. 
### Adding model preset argument (example --maity2016, --reddy2016 or --sopsc2016) in submit.py
Adding model preset argument (example --maity2016, --reddy2016 or --sopsc2016)
```
	parser.add_argument("--maity2016","--reddy2016","--sopsc2016",action="store_true",help="Maity & Reddy 2016 SOP-SC CA-CB. 10.1021/jacs.5b11300")'
```
### Setting up model specific coarse-graining and force-field parameters supported as input arguments in SuBMIT. (in submit.py)
Parameters such as level of coarse-graining, position of CG beads, force-constants, electrostatics, etc., are supported SuBMIT input argument and can be directly set. 

```python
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
```python
	if args.maity2016:
		ModelDir("reddy2016/sopsc.radii.dat").copy2("radii.dat")
		ModelDir("reddy2016/sopsc.cgmass.dat").copy2("cgmass.dat")
		ModelDir("reddy2016/sopsc.btparams.dat").copy2("interactions.pairs.dat")
```
## Adding model class in topology.py
We first created a new class Reddy2016 as a child class of Topology. An object of class Reddy2017, will therefore include all the set of public methods (functions) and variables which are part of the Topology. If a given method or variable is re-defined in this class, then their definition in Reddy2016 will override the one from Topology.
```python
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
> In the above equation $K_b$ is the bond force constant, $A_0$ defines the width of the FENE bond potential, ,$K_{rep}$ is the strength of the local (angle) and non-local repulsion terms, $\epsilon_{bb}$ and $\epsilon_{bs}$ are the strengths of the attractive contact pair potential for backbone-backbone and backbone-sidechain beads. $\{epsilon}_{sc}$ is the [Betancourt-Thirumalai sidechain-sidechain pair potential](https://github.com/sglabncbs/submit/blob/main/models/reddy2016/sopsc.btparams.dat)). $K_B$ is the Boltzmann constant and T is the simulation temperature.<br> 

Table below lists the methods present in the Topology class.
Method/Function | Input Parameters | Description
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

To implement the potential, methods for writing nonbonded parameters, bond lengths, bond angles, dihedrals and pairs sections in the protein topology files are to be re-written in the Reddy2016 class. These include, write_protein_nonbondparams(), write_protein_bonds(), write_protein_angles(),  write_protein_dihedrals() and write_protein_pairs(), respectively. Additionally, since Maity-Reddy 2016 models requires the input structure to have H-atoms, presence of the same must be assertedwhile the model topology object is being created. To achieve this, a method (say __check_H_atom__()) can be written and called when the object is being created (called in __init__()). Other model specific variables can also be defined in the __init__() method. 

By default, GROMACS only supports a power-12 term for repulsion potential and a power-6 term for the attractive potential. In the modified write_protein_nonbondparams() method, the attractive power-6 term can be added with a negative sign (making it repulsive) to the column corresponding to attractive potential in the nonbonded parameters section of the GROMACS topology files. For OpenSMOG .xml file, only the expression part of the code it to be changed.  
 
For bond length potential, the Preprocess object data is passed as an input argument “data” to the write_protein_bonds(). The Preprocess Bonds() method (data.Bonds()) is used to calculate bond lengths from the protein structure information which are then referenced using the “data.bonds” list. The default FENE implementation in GROMACS is different than the one shown in above equation. Hence, if files are being generated for GROMACS, for each native bond distance value ($r_0$), the potential energy (E) and corresponding force (F=-dE/dr) should be pre-calculated at different distances (r) and written to tabulated bond potential (lookup table) files using the write_bond_table() method of the Table class. Different bond table files (with unique indices) are needed for each unique $r_0$ value, and the corresponding table indices should be referenced in the bonds section of the topology file. if the files are being generated for OpenSMOG, then the FENE bond potential must be written as contact pair potential in the .xml file. Dummy bond entries with force constant value 0 energy units must be added to the bonds section of the .top file in order to avoid calculation of non-contact repulsion potential between bonded beads. 

The model lacks any angle or torsion potential. Hence, the modified write_protein_angles() and write_protein_dihedrals() methods need to write blank sections in the topology file (.top) with only the “[ angles ]” and “[ dihedrals ]” section headers.

Finally, the pairs section, similar to the default implementation of the write_protein_pairs() method, the re-written method in Reddy2016 calls Interactions() and Pairs() methods of Preprocess object data. The data.Interactions(pairs=True) method must be used to load custom pair interaction strength (Betancourt and Thirumalai side-chain potential) stored in “models/reddy2016” directory of the repository. The data.Pairs() method is used to determine contact pairs and corresponding native distances from the coarse-grained structure coordinates or the input contact map file. Unlike the default model, Maity-Reddy 2016 also uses a local repulsion between beads within 2 bonds. To achieve this the Preprocess Angles() methods (data.Angles()) can be used to generates the list data.angles that includes the triplets of angle forming beads (along with native angle values). A local repulsion term can then be defined between the first and the third beads in the triplet. For OpenSMOG .xml file, Parameters passed to the write_pairs_xml() method include the pair potential expression, the list of contact pairs, the dictionary of the expression parameters and the name of the contact potential. 

><b><i>NOTE: While adding new models with OpenSMOG support, it is important to note that the symmetrized or equivalent contacts will only be determined for the contact potential with the tag “contact” included in its name. Therefore, while adding the SOP-SC FENE bonds or the local repulsion pairs to OpenSMOG contacts, the term “contact” was not included in the potential name and hence these contacts were not symmetrized. </i></b>

Table below lists link to methods inherited from the Topology class. 
Method | Topology() | Reddy2016()
-- | -- | --
__init__() | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L1571) | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L2591)
__check_H_atom__() | Not present | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L2605)
write_protein_nonbondparams() | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L1655) | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L2619)
write_protein_bonds() | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L1887) | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L2650)
write_protein_angles() | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L1905) | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L2704)
write_protein_dihedrals() | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L1922) | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L2710)
write_protein_pairs() | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L1980) | [View Code](https://github.com/sglabncbs/submit/blob/0753cc4dc67d5e88a3a26b8b799477ffbc852126/topology.py#L2716)

### Adding condition for creating Reddy2016 object, instead of default Topology object. (in submit.py)

Finally at the end of the main() function, if the model preset is used, the Model object variable (named topdata in submit.py) must be assigned Reddy2016 object instead of Topology, and topdata.write_topfile() method should be called. Given that there are multiple predefined model presets already encoded in submit, multiple "if" and "elif" conditions are defined for different models presets. A new model can be added in between or (to keep it organized) right before the "else" that reverts to using default Topology class if no preset model is invoked. 
```python
		elif args.reddy2016:
			top=Reddy2016(allatomdata=pdbdata,fconst=fconst,CGlevel=CGlevel,Nmol=Nmol,cmap=(prot_contmap,nucl_contmap,inter_contmap),opt=opt)
			topdata=top.write_topfile(outtop=topfile,excl=excl_rule,rad=rad,charge=charge,bond_function=bond_function,CBchiral=CB_chiral)
		else:
			top=Topology(allatomdata=pdbdata,fconst=fconst,CGlevel=CGlevel,Nmol=Nmol,cmap=(prot_contmap,nucl_contmap,inter_contmap),opt=opt)
			topdata=top.write_topfile(outtop=topfile,excl=excl_rule,rad=rad,charge=charge,bond_function=bond_function,CBchiral=CB_chiral)
		
```
Thats it!!!. Time to test new model 

### Invoking the added model
Running Maity-Reddy 2016 for protein-L
```bash
python submit.py --sopsc2016 --aa_pdb 1HZ6_H.pdb #for GROMACS
```
or 
```bash
python submit.py --sopsc2016 --aa_pdb 1HZ6_H.pdb --opensmog #for OpenSMOG
```
><b><i>NOTE: After adding a new model, while not necessary, it's a good practice to add the corresponding example PDB file(s), submit input arguments and MD parameters along with MD run command(s) in the example subdirectory of the repository. </i></b>