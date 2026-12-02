'''
    Filename: delete_sandbox_drafts.py
    Notes: Delete all drafts in Zenodo sandbox; runs in conda env grizli39
    Author : Gemini + Ayan
    Created: 02-12-26
    Example: run delete_sandbox_drafts.py
'''

import time
import requests

# ================= CONFIGURATION =================
ACCESS_TOKEN = "By4lJyAxEEAGfmiUqd0TUlLXmI5LHtHvH2Kara01cAEj5ZOOzNOWlUx8wwTE"
DRY_RUN = False  # Set to False when you are ready to actually delete the drafts
# =================================================

BASE_URL = "https://sandbox.zenodo.org/api"
HEADERS = {"Authorization": f"Bearer {ACCESS_TOKEN}"}



def list_all_depositions():
    """Fetches all depositions belonging to the token's account across pages."""
    depositions = []
    page = 1
    size = 100
    while True:
        r = requests.get(
            f"{BASE_URL}/deposit/depositions",
            params={"page": page, "size": size, "status": "draft"},
            headers=HEADERS,
        )
        r.raise_for_status()
        batch = r.json()
        if not batch:
            break
        depositions.extend(batch)
        if len(batch) < size:
            break
        page += 1
    return depositions


if __name__ == "__main__":
    drafts = list_all_depositions()
    print(f"Found {len(drafts)} draft deposition(s) on Zenodo Sandbox.\n")

    for idx, dep in enumerate(drafts, 1):
        dep_id = dep["id"]
        title = dep.get("metadata", {}).get("title") or "(Untitled)"
        if DRY_RUN:
            print(f"[{idx}/{len(drafts)}] [DRY RUN] Would delete draft ID {dep_id}: {title}")
        else:
            r_del = requests.delete(f"{BASE_URL}/deposit/depositions/{dep_id}", headers=HEADERS)
            if r_del.status_code == 204:
                print(f"[{idx}/{len(drafts)}] Deleted draft ID {dep_id}: {title}")
            else:
                print(f"[{idx}/{len(drafts)}] Failed to delete {dep_id} ({r_del.status_code}): {r_del.text[:120]}")
            time.sleep(0.3)

    if DRY_RUN:
        print("\nDry run complete. Set DRY_RUN = False to permanently discard these drafts.")
    else:
        print("\nCleanup complete! Refresh sandbox.zenodo.org/me/uploads to verify.")

