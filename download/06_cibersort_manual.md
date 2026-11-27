# CIBERSORT (manual download, licence required)

CIBERSORT source code cannot be redistributed. To run step 11 (TME deconvolution):

1. Register (free for academic use) at https://cibersortx.stanford.edu and accept the CIBERSORT licence.
2. Download `CIBERSORT.R` (version 1.02, the R source distributed for CIBERSORT, used by immunedeconv) and the `LM22.txt` signature matrix.
3. Put both files in `data/raw/cibersort/` (`data/raw/cibersort/CIBERSORT.R`, `data/raw/cibersort/LM22.txt`).

Without these files step 11 stops at CIBERSORT; all other methods (TIMER, quanTIseq, MCP-counter, EPIC, xCell, ESTIMATE) do not need them.
