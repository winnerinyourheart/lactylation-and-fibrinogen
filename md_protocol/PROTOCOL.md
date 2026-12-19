# MD protocol and files

- Systems: built from PDB 3GHG (FGA 121–199, FGB 149–201, FGG 95–142; 180 residues).
- Systems differ only at FGG position 125 (PDB numbering; = UniProt K151) or 120 (= UniProt K146), which are unmodified lysine (WT), lactyl-lysine (K151Kla), or lactyl-lysine (K146Kla).
- Topologies (`system.xml`), equilibrated coordinates (`positions_eq.npy`) and full DCD trajectories are not tracked in git because of size; they are available from the authors.
- Restraints: `restraints/<system>.restraint_100ns_r.txt` lists the 72 backbone atoms (N, CA, C, O of three residues at each of the six truncation ends) restrained with k = 2.0 kcal mol^-1 A^-2 to the equilibrated positions.
- Seeds for replicas 2 and 3 (velocities at 310 K): WT 20261416 / 20261516; K151Kla 20261417 / 20261517; K146Kla 20261418 / 20261518. Replica 1 was started without an explicit seed (original protocol).
- Lactyl-lysine residue template: `params/kla_residue_template.xml` (used with amber14SB and AM1-BCC side-chain charges scaled to a net-neutral residue; see Methods).
