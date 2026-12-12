# JOSS submission evidence

AMBER2LAMMPS was submitted to JOSS in December 2026. This living document maps
public repository evidence to JOSS pre-review expectations and records known
limitations. It does not imply acceptance; scope and significance remain for
the JOSS editors and reviewers to assess.

| Expectation | Evidence | Status |
|---|---|---|
| OSI-approved open source license | `LICENSE` (MIT) | Met |
| Public source, issues and contribution path | GitHub repository; `CONTRIBUTING.md` | Met |
| Installable language-standard package | `pyproject.toml`; PyPI releases | Met |
| Tests and continuous integration | Python matrix, packaging, whitespace and required `sander` validation jobs | Met |
| Scientific correctness procedures | `validation/amber_family_mix/`; `validation/glycam_glucose/`; `validation/protein_ligand/`; `validation/amber_protein_water_ions/`; `validation/hmr_shake/`; `validation/c4_sander/`; `docs/support-matrix.md` | Met for the specific standalone GLYCAM, GAFF2 + GLYCAM, ff14SB + GAFF2, ff14SB + TIP3P + ions, HMR/SHAKE, and 12-6-4 fixtures documented in the support matrix |
| Agent-ready claim | `amber_to_lammps_mcp.py`; MCP tests; `docs/agent-readiness.md` | Bounded interface, provenance, compact responses and safety properties implemented; no quantitative token-saving claim is made without a reproducible benchmark |
| Clearly bounded research scope | `docs/support-matrix.md`; `docs/scientific-design.md` | Met |
| Release history and changelog | `CHANGELOG.md`; tagged `v1.0.0`, `v1.1.0` and `v1.2.0` releases | Met |
| Contribution, governance and support expectations | `CONTRIBUTING.md`; `GOVERNANCE.md` | Met |
| More than six months of public iterative development | Public Git history beginning September 2025 | Met by repository age; editors make the final assessment |
| Demonstrated research impact/use | `docs/research-use.md`; Sridhar, *Macromolecules* (2026), DOI [`10.1021/acs.macromol.6c02082`](https://doi.org/10.1021/acs.macromol.6c02082) | Met: the peer-reviewed study reports a GAFF-family/LAMMPS research workflow and cites AMBER2LAMMPS; recover the exact software version or commit before making a version-specific reproducibility claim |
| Feature-complete claimed scope | Support matrix | Validated for the specific fixtures listed; larger folded proteins and protein/carbohydrate mixtures remain outside the validated claims |
| JOSS manuscript and bibliography | `paper/paper.md`, `paper/paper.bib`; `.github/workflows/joss-paper.yml` | Submitted manuscript is public on `main` and passes the official Open Journals draft build |
| Accurate citation metadata | `CITATION.cff` | Version, release date, DOI and verified author ORCID recorded |
| AI usage disclosure | `AI_USAGE.md`; `paper/paper.md` | Tools, model labels, assistance scope and human verification recorded; keep current through review |
| Independent-user installation and research workflow | `docs/research-use.md`; [PR #3](https://github.com/askforarun/AMBER2LAMMPS/pull/3); [PolyMOF](https://github.com/Shi-Research-Group/PolyMOF) | Met: Andrew Schultz reports initial `pip` installation, use on a Linux workstation and compute cluster, CLI and Python conversions, and LAMMPS execution in a public PolyMOF workflow |

## Post-submission maintenance

The submitted claims remain bounded by `docs/support-matrix.md`. Research-use
evidence includes the peer-reviewed PVA--glutaraldehyde study and the public
independent PolyMOF workflow. Recovering the exact AMBER2LAMMPS version or
commit used in the PVA--glutaraldehyde study would strengthen its
reproducibility record but is not represented as currently available.

During editorial assessment and review, code, tests and documentation may
continue to improve through the public development workflow. Material changes
to scientific claims, validation evidence, authorship, conflicts of interest,
funding or AI usage must be reflected in the manuscript and disclosed through
the journal's process by the author.
