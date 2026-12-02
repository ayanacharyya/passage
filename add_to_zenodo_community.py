'''
    Filename: add_to_zenodo_community.py
    Notes: Add all published contributions to a given Zenodo community; runs in conda env grizli39
    Author : Gemini + Ayan
    Created: 02-12-26
    Example: run add_to_zenodo_community.py
'''

import re
import os
import time
import pandas as pd
import requests

ACCESS_TOKEN = "ZyONBaZWsEYxeZcaSONX8AZtMwBAa7lHrdaZvXA5ks3iKXxO9QK8fFjYM4nQ"
COMMUNITY_SLUG = "iauecrwg2026"

BASE_DIR = "/Users/acharyya/Library/CloudStorage/GoogleDrive-ayan.acharyya@inaf.it/My Drive/IAU_ECRWG_Nov2026"
SUMMARY_CSV = os.path.join(BASE_DIR, "zenodo_doi_summary.csv")

BASE_URL = "https://zenodo.org/api"
HEADERS = {
    "Authorization": f"Bearer {ACCESS_TOKEN}",
    "Content-Type": "application/json",
}

if __name__ == "__main__":

  df = pd.read_csv(SUMMARY_CSV)

  for idx, row in df.iterrows():
    doi = str(row.get("DOI", "")).strip()
    name = str(row.get("Name", "")).strip()

    # Extract numeric Zenodo record ID from DOI (e.g., 10.5281/zenodo.12345678 -> 12345678)
    m = re.search(r"zenodo\.(\d+)", doi)
    if not m:
      print(f"[{idx+1}] Skip {name}: no Zenodo record ID in DOI '{doi}'")
      continue

    record_id = m.group(1)
    payload = {"communities": [{"id": COMMUNITY_SLUG}]}
    r = requests.post(
        f"{BASE_URL}/records/{record_id}/communities",
        json=payload,
        headers=HEADERS,
    )

    if r.status_code in (200, 201, 202):
      print(f"[{idx+1}] Submitted record {record_id} ({name}) -> {COMMUNITY_SLUG}")
    else:
      print(
          f"[{idx+1}] Record {record_id} ({name}) status {r.status_code}:"
          f" {r.text[:160]}"
      )

    time.sleep(0.3)