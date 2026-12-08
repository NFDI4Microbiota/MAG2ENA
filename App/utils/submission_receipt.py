"""Interpret ENA acknowledgements consistently in the web and CLI submitters."""

import re
import time
from collections import defaultdict

import requests


def poll_receipt(poll_url, auth, timeout=900):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        response = requests.get(poll_url, auth=auth, headers={"Accept": "application/xml"}, timeout=30)
        if response.status_code == 200:
            return response.text
        response.raise_for_status()
        if response.status_code != 202:
            raise ValueError(f"Unexpected ENA polling status {response.status_code}.")
        time.sleep(5)
    raise TimeoutError("Timed out waiting for the ENA metadata receipt.")


def sample_accessions(receipt, requested):
    """Return unambiguous requested sample accessions and unresolved receipt errors."""
    if receipt.tag != "RECEIPT":
        raise ValueError("ENA returned an unexpected metadata receipt.")
    requested = set(requested)
    candidates = defaultdict(set)
    rejected = set()
    errors = []
    unscoped_error = False

    for sample in receipt.findall(".//SAMPLE"):
        alias, accession = sample.get("alias"), sample.get("accession")
        if alias in requested and accession:
            candidates[alias].add(accession)

    messages = receipt.findall(".//ERROR")
    for error in messages:
        message = error.text or "Unknown ENA metadata error"
        alias_match = re.search(r'\balias:\s*"([^"]+)"', message, re.I)
        accession_match = re.search(r'\baccession:\s*"([^"]+)"', message, re.I)
        alias = alias_match.group(1) if alias_match else None
        if (
            alias in requested
            and accession_match
            and re.fullmatch(r"(?:[EDS]RS|SAM[END][A-Z]?)\d+", accession_match.group(1))
            and re.search(r"\balready exists\b", message, re.I)
        ):
            candidates[alias].add(accession_match.group(1))
        else:
            errors.append(message)
            if alias in requested:
                rejected.add(alias)
            elif alias is None:
                unscoped_error = True

    status = receipt.get("success", "").lower()
    if status not in {"true", "1", "false", "0"}:
        return {}, [*errors, "ENA receipt is missing a valid success status."]
    if status in {"false", "0"} and not messages:
        return {}, ["ENA marked the receipt unsuccessful without an error message."]

    if status in {"false", "0"} and unscoped_error:
        return {}, errors

    accessions = {}
    for alias, values in candidates.items():
        if len(values) > 1:
            errors.append(f"Conflicting ENA sample accessions for {alias}.")
        elif alias not in rejected:
            accessions[alias] = next(iter(values))
    return accessions, errors


def assembly_submitted(result):
    """Webin-CLI 11 reports an assigned analysis accession after successful submission."""
    output = "\n".join(filter(None, (result.stdout, result.stderr)))
    return result.returncode == 0 and bool(re.search(
        r"The following analysis accession was assigned to the submission:\s*ERZ\d+\b",
        output, re.I,
    ))
