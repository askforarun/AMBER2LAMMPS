# Research use and adoption

JOSS requires demonstrated research use; anticipated future usefulness is not
enough. This file is the public record for verifiable AMBER2LAMMPS use cases.

## Evidence required for each use case

Add only information that the authors or users can verify:

- project or study title;
- research group or institution;
- system converted and AMBER-family force fields used;
- how the generated LAMMPS model was used;
- software version or Git commit;
- public paper, preprint, dataset, workflow or repository URL, when available;
- contact or acknowledgement permission for non-public work; and
- the independent user who reproduced installation or conversion.

## Documented uses

### Crosslink-density effects in dry PVA--glutaraldehyde networks

- **Study:** Arun Srikanth Sridhar, "Crosslink-Density Effects in
  Hydroxyl-Rich Networks: A Controlled-Topology Study of Dry Poly(vinyl
  alcohol)--Glutaraldehyde," *Macromolecules* (2026),
  <https://doi.org/10.1021/acs.macromol.6c02082>.
- **Group/institution:** School of Energy, Geoscience, Infrastructure and
  Society, Heriot-Watt University.
- **Research system:** dry, idealized poly(vinyl alcohol)--glutaraldehyde
  networks with prescribed tetrafunctional topology and inter-junction strand
  lengths of 17, 21 and 25.
- **Research task:** atomistic LAMMPS simulations were used to study how
  crosslink density affects hydrogen bonding, molecular structure, dynamics
  and high-rate apparent tensile response.
- **Force-field workflow:** the published study reports GAFF-family
  parameterization and cites AMBER2LAMMPS as the AMBER-topology-to-LAMMPS
  conversion software.
- **Public evidence:** the peer-reviewed article is open access under CC BY
  4.0 and cites the AMBER2LAMMPS ChemRxiv preprint in its reference list.
- **AMBER2LAMMPS version or commit:** not stated in the article. This must be
  recovered from the archived research inputs, scripts or provenance record
  before a version-specific reproducibility claim is made.
- **Project-specific validation:** not described here because the exact
  conversion record and validation commands have not yet been recovered. The
  repository's general `sander` fixtures validate the converter's supported
  mappings, but they are not a substitute for this study's provenance.

This publication establishes realized research use by the developer. An
independent-user installation or conversion report remains desirable evidence
of usability beyond the author and should be added when available.

## Template

```markdown
### Project title

- Group/institution:
- Public reference:
- AMBER2LAMMPS version or commit:
- Molecular system and force fields:
- Research task enabled by the conversion:
- Validation performed by the project:
- Independent user (with permission):
```
