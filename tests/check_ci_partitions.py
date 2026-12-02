"""Ensure that every registered CTest test belongs to one CI category."""

import json
import subprocess
import sys

CATEGORIES = {"engineering", "regression", "investigation"}


# Reject an empty suite, an unlabeled test or overlapping CI categories.
def classify(tests):
    groups = {label: [] for label in sorted(CATEGORIES)}
    names = set()
    for test in tests:
        name = test["name"]
        if name in names:
            raise ValueError(f"duplicate test name: {name}")
        names.add(name)
        labels = next((p["value"] for p in test.get("properties", [])
                       if p["name"] == "LABELS"), [])
        assigned = CATEGORIES.intersection(labels)
        if len(assigned) != 1:
            raise ValueError(f"{name}: expected exactly one CI category, found {sorted(assigned)}")
        groups[assigned.pop()].append(name)
    if not all(groups.values()):
        raise ValueError(f"empty CI category: {groups}")
    return groups


# Exercise the classifier before inspecting the configured CTest registry.
def self_test():
    fixture = [{"name": label, "properties": [{"name": "LABELS", "value": [label]}]}
               for label in sorted(CATEGORIES)]
    classify(fixture)
    for bad in (
        fixture + [{"name": "unclassified"}],
        fixture + [{"name": "overlap", "properties": [
            {"name": "LABELS", "value": ["engineering", "regression"]}]}],
        fixture[:-1],
        fixture + [fixture[0]],
    ):
        try:
            classify(bad)
        except ValueError:
            pass
        else:
            raise ValueError("CI category self-test did not reject invalid input")


if __name__ == "__main__":
    self_test()
    result = subprocess.run(
        ["ctest", "--test-dir", sys.argv[1], "--show-only=json-v1"],
        check=True, capture_output=True, text=True
    )
    groups = classify(json.loads(result.stdout)["tests"])
    for category, names in groups.items():
        print(f"{category}: {len(names)} test(s): {', '.join(names)}")
