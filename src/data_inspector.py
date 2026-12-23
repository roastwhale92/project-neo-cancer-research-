
import json
from pathlib import Path


def inspect_full_sample():

    path = Path("data/raw/cedar_full_sample.json")

    with path.open("r", encoding="utf-8") as file:
        records = json.load(file)

    print("\n========== NEO EVIDENCE EXPLORER ==========")

    print(f"Records retrieved: {len(records)}")

    for index, record in enumerate(records, start=1):

        print(f"\n--- RECORD {index} ---")

        for field, value in record.items():

            print(f"{field}: {value}")

    print("\n===========================================")


if __name__ == "__main__":
    inspect_full_sample()
