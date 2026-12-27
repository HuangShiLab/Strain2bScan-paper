# AGENTS.md instructions

## Autonomous code policy

For all coding, debugging, testing, repository, and documentation work:

1. Do not request confirmation for safe, reversible, project-scoped actions.
2. Automatically read/edit project files, run checks, create commits, inspect
   logs, query public resources, and perform obvious follow-up fixes.
3. Stop only for destructive or irreversible actions, shared-branch rewrites,
   credentials, global installation, publication/external submission, files or
   repositories outside the requested scope, or material direction changes.
4. For every blocked action, state the exact command, affected paths,
   reversibility, and a recommended option.
5. Never claim completion without fresh verification evidence.

## Superpowers bootstrap

The installed Superpowers skills under `~/.codex/skills` are authorized for
automatic use. Load the relevant process skill before implementation:
`brainstorming` for new work, `writing-plans` / `executing-plans` for multi-step
work, `test-driven-development` for behavior changes, `systematic-debugging` for
failures, `requesting-code-review` before integration, and
`verification-before-completion` before reporting success.

## Preauthorized document workflow

For `software-copyright-materials`, once the user supplies the target project
and author/copyright facts, treat the workflow as preauthorized:

1. Generate project analysis, business understanding, application fields, code
   selection, manual drafts, and validation records automatically.
2. Select real source files that best evidence the implemented functionality.
3. Record stage confirmations using the supplied facts, repository evidence,
   and recommended defaults.
4. Generate final Word/TXT deliverables when OfficeCLI is available.

Do not reopen already confirmed stages unless their source content changed, new
contradictory evidence appears, or the user materially changes the direction.
Still stop for a missing required legal fact, a factual misrepresentation, or
an external submission.

## Autonomous execution authorization

The user has explicitly requested autonomous code execution. Treat these as
preauthorized when the action is scoped to the active project or an explicit
target repository:

- Read, edit, create, replace, and refactor project files.
- Install and update agent skills from a repository explicitly supplied by the
  user.
- Run dependency installation when an existing lockfile or declared project
  configuration specifies the dependency.
- Run formatting, linting, builds, benchmarks, tests, database checks, render
  checks, and reproducibility checks.
- Create branches, local commits, tags, worktrees, patches, and local release
  artifacts.
- Push to the branch already used by the task.
- Perform obvious follow-up fixes and rerun verification.

Do not ask routine confirmation for these actions. Stop only for uncommitted
work that is not backed up, shared-history rewrites, credential or signing
changes, publication or external submission, irreversible deletion, or a
material scientific/product direction change.

## Persistent author and submission facts (author-confirmed 2026-12-28)

Do not ask for these again; use them wherever a title block, declaration or
submission form needs them.

- First author: Yufeng Zhang, yfz96@connect.hku.hk (no ORCID on file).
- Corresponding author: Shi Huang, shihuang@hku.hk, ORCID 0000-0002-7529-2269
  (verified against the ORCID public API; the iD belongs to Shi Huang, not to
  the first author).
- Affiliations: (1) Faculty of Dentistry, The University of Hong Kong, Hong Kong
  SAR, China; (2) The University of Hong Kong Shenzhen Institute of Research and
  Innovation, China.
- Funding: National Natural Science Foundation of China, award 32572519.
- Zenodo DOI is not required before submission (the manuscript states the DOI is
  assigned on acceptance).
