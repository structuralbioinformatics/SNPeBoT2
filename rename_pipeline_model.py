#!/usr/bin/env python3
"""Prepare a PDB file with the naming and numbering expected by ModCRElib."""

import argparse
from pathlib import Path

from SBILib.structure import PDB


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    parser.add_argument("template")
    parser.add_argument("tf")
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()

    structure = PDB(str(args.pdb))
    chain_id = None
    for chain in structure.proteins:
        start = chain.first_aminoacid.number
        stop = chain.last_aminoacid.number
        chain_id = chain.chain
        chain.renumber_residues(1)
        chain.renumber_atoms(1)
    if chain_id is None:
        parser.error(f"No protein chains found in {args.pdb}")
    output = args.output_dir / f"MODEL_sp__{args.tf}_HUMAN:{start}:{stop}_{args.template}_{chain_id}_1.pdb"
    structure.write(str(output))
    print(output)
