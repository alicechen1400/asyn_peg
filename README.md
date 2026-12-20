# Coarse-grained modeling of PEG on phase separation of a-Syn
The following instructions will show you how to run simulations and analysis for PEG monomers, a-Syn monomers, a-Syn dimers, and systems in which a-Syn undergoes phase separation.

## PEG Monomers
Download `top_hyres_mix.inp` under the toppar folder and user hyresbuilder to construct a PEG chain with 50, 100, or 200 units. Then, simulate the PEG monomer for 200 ns using the run.py script: e.g. 
`python ./run.py -c peg200.pdb -p peg200.psf -o test1 -t 298 -e non`

Note that you can specify the temperature, box size, output file name, input pdb and psf files, salt concentration, simulation ensemble, and MG2+ concentration using command line arguments. To change the length of the simulation, you must directly modify the run script.

Then, use the calc_rg.py script to find the radius of gyration of the PEG monomer at each frame (or at frames at specified intervals): e.g.
`python ./calc_rg_PEG.py --top peg200.psf --traj test1.dcd --out PEG200.dat`

## a-Syn Monomers
Get the protein sequence of a-Syn from UniProt and use HyresBuilder pepbuilder to construct the sequence of residues with charged termini. Then, use the 'run.py' script to simulate the a-Syn monomer for 200 ns and save a frame to capture a possible a-Syn state (to enable packing in later simulations of phase separation, choose a compact state). e.g. 'asyn.pdb'

Use HyresBuilder genpsf to create the psf file for the protein.

Then, use the 'run.py' script to simulate the a-Syn monomer for 2 μs. e.g 'python run.py -c asyn.pdb -p asyn.psf -o a_syn -t 298 -e non -s 150'
Note, you can adjust the length of the simulation by directly modifing the 'run.py' file.

Then, use the analysis scripts in the folder to examine various structural properties such as secondary structure, global Rg, and residue contact maps. 
e.g. 'python calc_rg.py --top asyn.psf --traj a_syn.dcd --out rg.dat'


Alice R. Chen, Deerfield Academy
