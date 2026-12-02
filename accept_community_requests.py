'''
    Filename: accept_community_requests.py
    Notes: Accept all requested publications to a given Zenodo community; runs in conda env grizli39
    Author : Gemini + Ayan
    Created: 02-12-26
    Example: run accept_community_requests.py
'''

import time
import requests

ACCESS_TOKEN = "ZyONBaZWsEYxeZcaSONX8AZtMwBAa7lHrdaZvXA5ks3iKXxO9QK8fFjYM4nQ"
DRY_RUN = False  # Set to False once you see the expected requests listed

BASE_URL = "https://zenodo.org/api"
HEADERS = {
    "Authorization": f"Bearer {ACCESS_TOKEN}",
    "Content-Type": "application/json",
}


def fetch_all_requests():
  items = []
  page = 1
  size = 100
  while True:
    r = requests.get(
        f"{BASE_URL}/requests", params={"page": page, "size": size}, headers=HEADERS
    )
    r.raise_for_status()
    data = r.json()
    hits = data.get("hits", {}).get("hits", [])
    if not hits:
      break
    items.extend(hits)
    if len(hits) < size:
      break
    page += 1
  return items


if __name__ == "__main__":
  reqs = fetch_all_requests()
  print(f"Total requests returned: {len(reqs)}\n")

  open_like = []
  for req in reqs:
    status = str(req.get("status", "")).lower()
    is_open = req.get("is_open")
    if is_open is True or status in ("open", "submitted", "pending_review"):
      open_like.append(req)

  print(f"Open/pending-like requests: {len(open_like)}\n")
  for i, req in enumerate(open_like, 1):
    req_id = req.get("id")
    title = req.get("title") or "(No title)"
    receiver = req.get("receiver")
    if DRY_RUN:
      print(
          f"[{i}/{len(open_like)}] [DRY RUN] id={req_id} | status={req.get('status')}"
          f" | receiver={receiver} | {title}"
      )
    else:
      r_acc = requests.post(
        f"{BASE_URL}/requests/{req_id}/actions/accept",
        json={"payload": {"content": "Accepted for IAU ECRWG 2026"}},
        headers=HEADERS,
        )
      if r_acc.status_code in (200, 202):
        print(f"[{i}/{len(open_like)}] Accepted {req_id}: {title}")
      else:
        print(
            f"[{i}/{len(open_like)}] Failed {req_id} ({r_acc.status_code}):"
            f" {r_acc.text[:160]}"
        )
      time.sleep(0.3)
