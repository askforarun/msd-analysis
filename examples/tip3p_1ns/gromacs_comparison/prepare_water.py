"""Convert the local water record for GROMACS; retain every saved frame."""
from pathlib import Path
import MDAnalysis as mda

ROOT = Path(__file__).resolve().parents[3]
OUTPUT_DIR = Path("gromacs-water")


def main():
    u = mda.Universe(
        str(ROOT / "examples/tip3p_1ns/topology.pdb"),
        str(ROOT / "examples/tip3p_1ns/trajectory.dcd"),
    )
    oxygen = u.select_atoms("name O")
    if not len(oxygen):
        raise ValueError("The water oxygen selection is empty")
    OUTPUT_DIR.mkdir()  # A fresh directory avoids overwriting existing files.
    oxygen.write(str(OUTPUT_DIR / "water-oxygen.pdb"))
    with mda.Writer(str(OUTPUT_DIR / "water-oxygen.trr"), n_atoms=len(oxygen)) as writer:
        for ts in u.trajectory:
            writer.write(oxygen)
    print(f"Saved {len(u.trajectory)} frames and {len(oxygen)} oxygen sites; no resampling")


if __name__ == "__main__":
    main()
