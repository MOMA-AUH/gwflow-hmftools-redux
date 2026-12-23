from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ReduxReference:
    """Explicit GRCh38 reference files. A partial reference is allowed."""

    fasta: str | Path
    fai: str | Path
    sequence_dict: str | Path
    genome_version: int

    def __post_init__(self):
        if type(self.genome_version) is not int or self.genome_version != 38:
            raise ValueError("REDUX requires genome_version=38")
