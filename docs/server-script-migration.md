# Server script migration guide

Use this checklist for every script copied from the analysis server.

## Before copying

1. Identify the script's inputs, outputs, dependencies, and place in the analysis plan.
2. Copy code only. Do not copy data, results, scheduler logs, shell history, credentials, or private metadata.
3. Confirm whether the script is original, adapted from GRENEPIPE/LOCO-PIPE, or copied from another source. Preserve license notices and attribution.

## Sanitize locally

- Replace absolute server paths with configuration keys.
- Replace real sample and population identifiers with neutral placeholders in examples and tests.
- Remove usernames, hostnames, email addresses, tokens, storage endpoints, and job-account names.
- Move tunable constants into `config/config.example.yaml`.
- Add a short header describing purpose, inputs, outputs, dependencies, and provenance.
- Make random seeds explicit.
- Write logs and outputs below configured directories rather than beside source code.

## Integrate

- Shell commands that form a deterministic file transformation belong in a Snakemake rule.
- Reusable Python or R logic belongs in `workflow/scripts/` and receives paths from Snakemake.
- A distinct software stack belongs in its own file under `workflow/envs/`.
- Cluster resources belong in rules or the profile, not in hard-coded submission commands.

## Validate

- Run syntax and formatting checks.
- Perform a Snakemake dry run.
- Test with synthetic or openly shareable miniature inputs.
- Confirm reruns are idempotent and interrupted jobs can resume.
- Review the staged Git diff and run the privacy checklist before committing.

