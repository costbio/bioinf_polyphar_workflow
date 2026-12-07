"""The subset of skimgpt.utils that prompt_library imports, copied verbatim
from stewart-lab/skimgpt @ 4140f5e02d2506aa476d2dd97713959b94d0af75."""
import re

PMID_PATTERN = re.compile(r"PMID:\s*(\d+)")
ABSTRACT_DELIMITER = "===END OF ABSTRACT==="


def extract_pmid(text: str) -> str:
    match = PMID_PATTERN.search(text)
    return match.group(1) if match else ""


def extract_pmids(text: str) -> list[str]:
    return PMID_PATTERN.findall(text)
