
import json
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode


API_URL = "https://cedar-api.iedb.org/epitope_search"


def fetch_neoantigens(limit=50):
    """Retrieve a small sample of human neoantigen records."""

    params = {
        "limit": limit,

        "host_organism_iri_search": "ov.{NCBITaxon:9606}",
        "neoantigen_bool": "eq.1"
    }

    url = f"{API_URL}?{urlencode(params)}"

    request = Request(
        url,
        headers={"Accept": "application/json",
                 "User-Agent": "NEO-Research/0.3"}
    )

    with urlopen(request, timeout=30) as response:
        records = json.loads(response.read().decode("utf-8"))

    return records


def save_records(records):
    """Save original records without changing their labels."""

    output_dir = Path("data/raw")
    output_dir.mkdir(parents=True, exist_ok=True)

    output_file = output_dir / "cedar_full_sample.json"

    with output_file.open("w", encoding="utf-8") as file:
        json.dump(records, file, indent=2)

    print(f"Saved {len(records)} records to {output_file}")


def main():
    print("NEO v0.3 - CEDAR Data Connector")
    print("Connecting to CEDAR...")

    try:
        records = fetch_neoantigens(limit=3)

        print(f"Retrieved {len(records)} records.")

        save_records(records)

        print("Data retrieval completed.")

    except Exception as error:
        print(f"Data retrieval failed: {error}")


if __name__ == "__main__":
    main()
