# Coarse-grained modeling of PEG on phase separation of a-Syn
The following instructions will show you how to run simulations and analysis for PEG monomers, a-Syn monomers, a-Syn dimers, and systems in which a-Syn undergoes phase separation.

## PEG Monomers
Download `top_hyres_mix.inp` under the toppar folder and user hyresbuilder to construct a PEG chain with 50, 100, or 200 units. Then, simulate the PEG monomer for 200 ns using the run.py script: e.g. 
`python ./run.py -c peg200.pdb -p peg200.psf -o test1 -t 298 -e non`

Note that you can specify the temperature, box size, output file name, input pdb and psf files, salt concentration, simulation ensemble, and MG2+ concentration using command line arguments. To change the length of the simulation, you must directly modify the run script.

Then, use the calc_rg.py script to find the radius of gyration of the PEG monomer at each frame (or at frames at specified intervals): e.g.
`python ./calc_rg_PEG.py --top peg200.psf --traj test1.dcd --out PEG200.dat`


Alice R. Chen, Deerfield Academy
