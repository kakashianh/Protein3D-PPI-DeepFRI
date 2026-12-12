# Project rules

## Git workflow

- Never commit directly to `main`.
- For every change, create a new branch from main-branch with a clear name, for example
  `feat/PPD-5-structure-crawler` or `fix/postgres-port`.
- Commit with a short message that says why the change was made.
- Push the branch to GitHub.
- Open a pull request with `gh pr create --base main --head <branch>`.
- Do not merge the pull request unless the user asks.

## Local setup

- Python: create `ingestion/.venv` and install `ingestion/requirements.txt`.
- Database: `docker compose up -d postgres`. Postgres is published on host
  port `5434` because port `5432` is used by another project on this machine.

## Answers

- Write every answer to `ANSWER.md` in the project root
  (`D:\source-code\protein3D-ppi\Protein3D-PPI-DeepFRI\ANSWER.md`), not only in the chat.
- After you write the answer file, reply only `ok` in the Freebuff chat.
