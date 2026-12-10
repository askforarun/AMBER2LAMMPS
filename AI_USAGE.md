# AI usage disclosure

Generative AI has assisted development of AMBER2LAMMPS and must be disclosed in
any JOSS submission. This record describes the assistance identified during
development and manuscript preparation.

## Tools and scope

- **OpenAI Codex (GPT-5.6 Sol; exact hosted checkpoint revision not exposed):**
  assisted with code review, implementation and refactoring suggestions, test
  scaffolding, CI configuration, validation scripts, documentation drafting,
  release preparation and repository-readiness checks.
- **Anthropic Claude Opus 5.5:** assisted with independent code and
  scientific-claim reviews supplied to the author.
- **xAI Grok 4.7 and 4.6:** assisted with independent repository-based audits
  of the related-tool comparison and charge benchmark wording.

AI suggestions were used in converter code, regression tests, GitHub Actions,
the GAFF2/GLYCAM `sander` validation bundle, project documentation, and the
JOSS manuscript draft.

## Human responsibility

The human author reviewed and edited the AI-assisted outputs, ran the automated
tests, executed the independent `sander` and LAMMPS comparisons, inspected the
reported numerical differences, and retained responsibility for scientific
design decisions, release actions, accuracy, originality and licensing.

## Disclosure maintenance

The author must keep this disclosure current if additional AI systems are used.
Where a hosted checkpoint revision is not exposed, the product and model label
displayed to the author is reported. AI will not be used to conduct substantive
conversational interactions with JOSS editors or reviewers.
