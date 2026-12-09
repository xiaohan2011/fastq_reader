# Repository maintenance

## Verify the base before changing code

- Fetch the relevant remote branches before creating or extending a feature branch.
- Identify the intended base from the task and repository history. Normally compare
  against `origin/main`; also inspect active branches containing related fixes.
  Do not assume the currently checked-out branch is up to date, or choose a base
  solely from a commit date.
- Compare ancestry and changed files. Preserve newer configuration, platform/tool
  lookup, notebook, dependency-lock, tests, and CI changes when integrating a feature.
- When a feature branch is behind relevant fixes, merge the verified base or move
  the feature onto it without discarding user edits. Resolve conflicts by retaining
  both intended behaviors; never take an entire side merely to clear a conflict.
- Before pushing, verify that the chosen base commits are ancestors of HEAD with
  `git merge-base --is-ancestor BASE HEAD`, run the affected tests, and check the
  remote branch after the push. Report the branch and verified commit.

## Local configuration and biological data

- Keep machine-specific settings in the ignored `.fastq-reader.local.json` file.
- Do not commit sequencing reads, references, generated analysis outputs, or credentials.
- Test native-tool lookup and IGV resource paths when changing session generation.
  Preserve custom sessions and correct reference coordinates for BED annotations.
