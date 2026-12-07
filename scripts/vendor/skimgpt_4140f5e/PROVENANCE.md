# Vendored skimgpt prompt code

Source: https://github.com/stewart-lab/skimgpt
Commit: 4140f5e02d2506aa476d2dd97713959b94d0af75 (2026-12-03T22:58:17Z)
Retrieved: 2026-12-07T12:09:10+03:00

`skimgpt/prompt_library.py` and `skimgpt/scoring_guidelines.py` are **byte-exact
copies**. They are vendored, not reimplemented, so that the prompts and the
A-B-C JSON schema used by `scripts/skim_claude_score.py` are provably the ones
SKiM-GPT publishes.

`skimgpt/__init__.py` and `skimgpt/utils.py` are written here: the real package
pulls in torch, tritonclient, Biopython and HTCondor, none of which the prompt
code needs. `utils.py` copies only `PMID_PATTERN`, `ABSTRACT_DELIMITER`,
`extract_pmid` and `extract_pmids` from the same commit.

Verify the copies are unmodified:

    sha256sum skimgpt/prompt_library.py skimgpt/scoring_guidelines.py
f29fe378b306fd327113b4c52cc99f01df8ebaa7e43b04a7eb8df0c54ffd3cb0  skimgpt/prompt_library.py
7b343b4e82762c18b4d0b0140c2319d146a888ec0374ac105daca5f24b67a0c5  skimgpt/scoring_guidelines.py
