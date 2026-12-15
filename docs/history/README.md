# Dated records

Reviews, plans, migration records and verification logs of the
WingPropellerUVLM work, oldest first. Each describes the code as it was on its
date: file paths, commands and environment variables in them may no longer
exist. The current documentation is in [`../src`](../src) (built with
Documenter) and in the READMEs under `lib/WingPropellerUVLM`.

| Folder or file | Date | Contents |
|:--|:--|:--|
| [`uvlm_aerobeams_2026-09-14`](uvlm_aerobeams_2026-09-14/REVIEW.md) | 14 Sep 2026 | Review of the Chang convergence, WingPropellerUVLM and AeroBeams integration, with smoke-test evidence |
| [`migration_plan_2026-09`](migration_plan_2026-09/UVLM_AEROBEAMS_MIGRATION.md) | Sep 2026 | Plan and LaTeX proposal for moving the UVLM code to AeroBeams terminology and structure |
| [`migration_2026-09-15`](migration_2026-09-15/README.md) | 15 Sep 2026 | The implemented migration: LaTeX analysis guide, verification report and source fingerprints |
| [`generalization_2026-09-21`](generalization_2026-09-21/WING_PROPELLER_GENERALIZATION_REPORT.md) | 21 Sep 2026 | Audit and report of the generalization from Chang/Xu/Bohnisch branches to physical case data |
| [`efficiency_2026-10-19`](efficiency_2026-10-19/README.md) | 19 Oct 2026 | Efficiency review, allocation measurements and the implemented changes |
| [`notation_2026-11-10`](notation_2026-11-10/NOTATION_VALIDATION.md) | 10 Nov 2026 | Validation of the notation pass that set the conventions in `CODE_STYLE.md` |
| [`aerobeams_update_2026-11-11.md`](aerobeams_update_2026-11-11.md) | 11 Nov 2026 | Assessment before updating to AeroBeams 1.0 |
| [`aerobeams_v1_migration`](aerobeams_v1_migration/README.md) | 12 Nov 2026 | The AeroBeams 1.0 migration, with its test logs and checks |
| [`chang_linear_walkthrough`](chang_linear_walkthrough/TECHNICAL_CODE_WALKTHROUGH.md) | Before Dec 2026 | Line-by-line audit of the linear Chang case as it was before the reorganization |
| [`uvlm_speedup_2026-12-15`](uvlm_speedup_2026-12-15/PLAN.md) | 15 Dec 2026 | Measured UVLM cost breakdown (Chang twin, Pazy) and the plan to speed up UVLM simulations |

The December 2026 reorganization into `src`, `examples`, `test` and `dev` is
recorded in the git history of branch `cleanup/wingpropelleruvlm`, one commit
per step.
