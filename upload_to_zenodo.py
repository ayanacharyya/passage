'''
    Filename: upload_to_zenodo.py
    Notes: Upload talks and posters from a given excel sheet, for the IAU ECRWG conference; runs in conda env grizli39
    Author : Gemini + Ayan
    Created: 02-12-26
    Example: run upload_to_zenodo.py
'''

import os
import re
import sys
import time
import requests
import pandas as pd

# ================= CONFIGURATION =================
USE_SANDBOX = False          # True = sandbox.zenodo.org | False = zenodo.org
AUTO_PUBLISH = True        # Set True ONLY after checking drafts in Zenodo
ACCESS_TOKEN = "ZyONBaZWsEYxeZcaSONX8AZtMwBAa7lHrdaZvXA5ks3iKXxO9QK8fFjYM4nQ"
COMMUNITY_SLUG = "iauecrwg2026"

BASE_DIR = "/Users/acharyya/Library/CloudStorage/GoogleDrive-ayan.acharyya@inaf.it/My Drive/IAU_ECRWG_Nov2026"
TALK_XLSX = os.path.join(BASE_DIR, "Talk slides submission for IAU ECRWG Conference 2026 (Responses).xlsx")
POSTER_XLSX = os.path.join(BASE_DIR, "Poster submission for IAU ECRWG Conference 2026 (Responses).xlsx")
MASTER_XLSX = os.path.join(BASE_DIR, "Synergies between Observational and Theoretical Astronomy_ Results, Challenges and Future Prospects (odpovede).xlsx")
# =================================================

BASE_URL = "https://sandbox.zenodo.org/api" if USE_SANDBOX else "https://zenodo.org/api"
HEADERS = {"Authorization": f"Bearer {ACCESS_TOKEN}"}

VALID_EXTS = (".pdf", ".pptx", ".ppt", ".key", ".odp")


def extract_drive_id(drive_url):
    match = re.search(r"(?:id=|/d/)([a-zA-Z0-9_-]+)", str(drive_url))
    return match.group(1) if match else None


def find_local_submission_file(drive_url, first_name, last_name, upload_type):
    """Finds the matching file in BASE_DIR by Google Drive ID or presenter name."""
    file_id = extract_drive_id(drive_url)
    root_entries = [
        f for f in os.listdir(BASE_DIR)
        if os.path.isfile(os.path.join(BASE_DIR, f)) and not f.startswith(".")
    ]

    # 1. Exact Google Drive ID prefix match in BASE_DIR
    if file_id:
        id_matches = [f for f in root_entries if f.startswith(file_id)]
        if id_matches:
            return os.path.join(BASE_DIR, id_matches[0])

    # 2. Fallback to final_talks / final_posters folders by last name
    sub_folder = "final_talks" if upload_type == "presentation" else "final_posters"
    sub_path = os.path.join(BASE_DIR, sub_folder)
    if os.path.isdir(sub_path):
        last_clean = re.sub(r"[^a-zA-Z]", "", last_name).lower()
        for fname in os.listdir(sub_path):
            if not fname.startswith(".") and last_clean and last_clean in re.sub(r"[^a-zA-Z]", "", fname).lower():
                return os.path.join(sub_path, fname)

    return None


def get_zenodo_filename(local_path, first_name, last_name):
    """Returns a clean filename with an extension (defaulting to .pdf if missing)."""
    base = os.path.basename(local_path)
    # Strip leading Drive ID if present
    cleaned = re.sub(r"^[a-zA-Z0-9_-]{20,}_+", "", base)
    if not cleaned:
        cleaned = f"{last_name}_{first_name}"

    if not cleaned.lower().endswith(VALID_EXTS):
        cleaned = f"{cleaned}.pdf"
    return cleaned


def load_master_lookup(master_path):
    lookup = {}
    if not master_path or not os.path.exists(master_path):
        return lookup
    df_m = pd.read_excel(master_path)
    df_m = df_m.rename(columns=str.strip) # to strp leading and trailing whitespaces in column names
    title_col = next((c for c in df_m.columns if "title" in c.lower()), None)
    for _, r in df_m.iterrows():
        full = str(r.get("Full name", "")).strip()
        if full:
            lookup[full.lower()] = {
                "affiliation": str(r.get("Affiliation", "")).strip(),
                "title": str(r.get(title_col, "")).strip() if title_col else "",
                "abstract": str(r.get("Abstract", "")).strip(),
            }
    return lookup


def upload_record(item):
    # Verify file is non-empty and not an HTML error page
    if os.path.getsize(item["filepath"]) == 0:
        return "Empty File", "", ""
    with open(item["filepath"], "rb") as chk:
        head = chk.read(16).lstrip()
        if head.lower().startswith(b"<!doctype html") or head.lower().startswith(b"<html"):
            return "Invalid File (HTML)", "", ""

    # 1. Create empty deposition
    r = requests.post(f"{BASE_URL}/deposit/depositions", json={}, headers=HEADERS)
    if r.status_code != 201:
        return "Create Failed", "", r.text
    dep = r.json()
    dep_id = dep["id"]
    bucket_url = dep["links"]["bucket"]

    # 2. Upload file with clean .pdf filename
    upload_name = get_zenodo_filename(item["filepath"], item["first_name"], item["last_name"])
    with open(item["filepath"], "rb") as fp:
        r_up = requests.put(f"{bucket_url}/{upload_name}", data=fp, headers=HEADERS)
    if r_up.status_code not in (200, 201):
        return "File Upload Failed", "", r_up.text

    # 3. Set metadata
    creator = {"name": f"{item['last_name']}, {item['first_name']}"}
    if item["affiliation"]:
        creator["affiliation"] = item["affiliation"]

    metadata = {
        "metadata": {
            "title": item["title"],
            "upload_type": item["upload_type"],
            "description": item["description"],
            "creators": [creator],
            "access_right": "open",
            "license": "cc-by-4.0",
            "communities": [{"identifier": COMMUNITY_SLUG}],
            "conference_title": "Synergies between Observational and Theoretical Astronomy: Results, Challenges and Future Prospects",
            "conference_acronym": "IAU ECRWG 2026",
            "conference_dates": "17-19 November 2026",
            "conference_place": "Online / Virtual",
        }
    }

    r_meta = requests.put(f"{BASE_URL}/deposit/depositions/{dep_id}", json=metadata, headers=HEADERS)
    if r_meta.status_code != 200:
        return "Metadata Failed", "", r_meta.text

    doi = r_meta.json()["metadata"]["prereserve_doi"]["doi"]

    if AUTO_PUBLISH:
        r_pub = requests.post(f"{BASE_URL}/deposit/depositions/{dep_id}/actions/publish", headers=HEADERS)
        if r_pub.status_code == 202:
            return "Published", doi, ""
        return f"Publish Failed ({r_pub.status_code})", doi, r_pub.text

    return "Draft Ready", doi, ""


if __name__ == "__main__":
    master_lookup = load_master_lookup(MASTER_XLSX)
    records_to_process = []

    # --- 1. Talks ---
    df_talks = pd.read_excel(TALK_XLSX)
    df_talks = df_talks.sort_values("Timestamp").drop_duplicates(
        subset=["Your first name", "Your last name"], keep="last"
    )
    for _, row in df_talks.iterrows():
        first = str(row["Your first name"]).strip()
        last = str(row["Your last name"]).strip()
        full_lower = f"{first} {last}".lower()
        affil = str(row["Your current affiliation (institute)"]).strip()
        title = str(row["The title of your talk"]).strip()
        drive_url = row["Upload your talk here (PDF/Powerpoint/Keynote)"]
        abstract = master_lookup.get(full_lower, {}).get(
            "abstract",
            f"Talk slides presented by {first} {last} at the IAU ECRWG Online Conference 2026."
        )
        records_to_process.append({
            "first_name": first,
            "last_name": last,
            "affiliation": affil,
            "title": title,
            "description": abstract,
            "upload_type": "presentation",
            "drive_url": drive_url,
        })

    # --- 2. Posters ---
    df_posters = pd.read_excel(POSTER_XLSX)
    perm_col = "Do we have your permission to upload your poster to a Zenodo repository after the conference?"
    df_posters = df_posters[df_posters[perm_col].astype(str).str.strip().str.lower() == "yes"]
    df_posters = df_posters.sort_values("Timestamp").drop_duplicates(
        subset=["Your first name", "Your last name"], keep="last"
    )
    for _, row in df_posters.iterrows():
        first = str(row["Your first name"]).strip()
        last = str(row["Your last name"]).strip()
        full_lower = f"{first} {last}".lower()
        drive_url = row["Upload your poster here (1 page, PDF format)"]
        info = master_lookup.get(full_lower, {})
        affil = info.get("affiliation", "")
        title = info.get("title") or f"Poster: {first} {last} — IAU ECRWG Conference 2026"
        abstract = info.get("abstract") or f"Conference poster presented by {first} {last} at the IAU ECRWG Online Conference 2026."
        records_to_process.append({
            "first_name": first,
            "last_name": last,
            "affiliation": affil,
            "title": title,
            "description": abstract,
            "upload_type": "poster",
            "drive_url": drive_url,
        })

    print(f"Total items queued: {len(records_to_process)}\n")

    summary = []
    for idx, item in enumerate(records_to_process, 1):
        full_name = f"{item['first_name']} {item['last_name']}"
        local_path = find_local_submission_file(
            item["drive_url"], item["first_name"], item["last_name"], item["upload_type"]
        )
        if not local_path or not os.path.exists(local_path):
            print(f"[{idx}/{len(records_to_process)}] SKIPPED {full_name}: Local file not found.")
            summary.append({"Name": full_name, "Type": item["upload_type"], "Status": "Local File Not Found", "DOI": ""})
            continue

        item["filepath"] = local_path
        status, doi, err = upload_record(item)
        print(f"[{idx}/{len(records_to_process)}] {full_name} ({item['upload_type']}) -> {status} | DOI: {doi}")
        if err:
            print(f"    Details: {err[:150]}")
        summary.append({"Name": full_name, "Type": item["upload_type"], "Title": item["title"], "Status": status, "DOI": doi})
        time.sleep(0.4)

    out_csv = os.path.join(BASE_DIR, "zenodo_doi_summary.csv")
    pd.DataFrame(summary).to_csv(out_csv, index=False)
    print(f"\nFinished! Summary saved to {out_csv}")
