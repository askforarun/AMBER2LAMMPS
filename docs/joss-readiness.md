# JOSS readiness evidence

This document maps repository evidence to JOSS pre-review expectations. It is
not a claim that the project is ready to submit; unresolved gates remain
explicit.

| Expectation | Evidence | Status |
|---|---|---|
| OSI-approved open source license | `LICENSE` (MIT) | Met |
| Public source, issues and contribution path | GitHub repository; `CONTRIBUTING.md` | Met |
| Installable language-standard package | `pyproject.toml`; PyPI releases | Met |
| Tests and continuous integration | Python matrix, packaging, whitespace and required `sander` validation jobs | Met |
| Scientific correctness procedures | `validation/amber_family_mix/`; `validation/glycam_glucose/`; `validation/amber_protein_water_ions/`; `docs/support-matrix.md` | Met for standalone GLYCAM06j-1 glucose, GAFF2 + GLYCAM, and ff14SB + TIP3P + NaCl fixtures |
| Agent-ready claim | `amber_to_lammps_mcp.py`; MCP tests; `docs/agent-readiness.md` | Interface and safety properties implemented; reproducible context-size benchmark still required before submission |
| Clearly bounded research scope | `docs/support-matrix.md`; `docs/scientific-design.md` | Met |
| Release history and changelog | `CHANGELOG.md`; annotated `v1.0.0` and `v1.1.0` releases | Met |
| Contribution, governance and support expectations | `CONTRIBUTING.md`; `GOVERNANCE.md` | Met |
| More than six months of public iterative development | Public Git history beginning September 2025 | Met by repository age; editors make the final assessment |
| Demonstrated research impact/use | `docs/research-use.md`; Sridhar, *Macromolecules* (2026), DOI [`10.1021/acs.macromol.6c02082`](https://doi.org/10.1021/acs.macromol.6c02082) | Met: the peer-reviewed study reports a GAFF-family/LAMMPS research workflow and cites AMBER2LAMMPS; recover the exact software version or commit before making a version-specific reproducibility claim |
| Feature-complete claimed scope | Support matrix | Validated for the specific systems listed; larger folded proteins and protein/ligand or protein/carbohydrate mixtures remain planned and must not be claimed |
| JOSS manuscript and bibliography | `paper/paper.md`, `paper/paper.bib` | Draft restored and updated with peer-reviewed research-use evidence; final author review required |
| Accurate citation metadata | `CITATION.cff` | Version, release date, DOI and verified author ORCID recorded |
| AI usage disclosure | `AI_USAGE.md`; `paper/paper.md` | Tools, model labels, assistance scope and human verification recorded; keep current through review |
| Independent-user installation and research workflow | `docs/research-use.md`; [PR #3](https://github.com/askforarun/AMBER2LAMMPS/pull/3); [PolyMOF](https://github.com/Shi-Research-Group/PolyMOF) | Met: Andrew Schultz reports initial `pip` installation, use on a Linux workstation and compute cluster, CLI and Python conversions, and LAMMPS execution in a public PolyMOF workflow |

## Submission gate

Do not submit until the manuscript receives final author review. The
research-use gate has peer-reviewed evidence, and the independent-user gate is
supported by the public PolyMOF report and workflow. Recovering the exact
AMBER2LAMMPS version or commit used in the published PVA--glutaraldehyde study
would strengthen its reproducibility record. Additional protein/solvent/ion
validation is required only if the paper claims those systems as supported;
alternatively, the paper
must use the narrower validated scope shown in the support matrix.
