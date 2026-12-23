
import json
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode


API_URL = "https://cedar-api.iedb.org"


def fetch_assays():

    path = Path("data/raw/cedar_full_sample.json")

    with path.open("r", encoding="utf-8") as file:
        records = json.load(file)

    assay_ids = sorted({
        assay_id
        for record in records
        for assay_id in (record.get("elution_ids") or [])
    })

    if not assay_ids:
        print("No linked MHC assay IDs found.")
        return []

    params = {
        "elution_id": "in.(" + ",".join(map(str, assay_ids)) + ")"
    }

    url = f"{API_URL}/mhc_search?{urlencode(params)}"

    request = Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "NEO-Research/0.4"
        }
    )

    with urlopen(request, timeout=30) as response:
        return json.loads(response.read().decode("utf-8"))


def main():

    print("\n========== NEO ASSAY EXPLORER ==========")

    try:
        assays = fetch_assays()

        print(f"Assay records retrieved: {len(assays)}")

        output = Path("data/raw/cedar_assays.json")
        output.parent.mkdir(parents=True, exist_ok=True)

        with output.open("w", encoding="utf-8") as file:
            json.dump(assays, file, indent=2)

        print(f"Saved to: {output}")

        for index, assay in enumerate(assays[:3], 1):
            print(f"\n--- ASSAY {index} ---")

            for key, value in assay.items():
                print(f"{key}: {value}")

    except Exception as error:
        print(f"Assay retrieval failed: {error}")

    print("\n========================================")


if __name__ == "__main__":
    main()
