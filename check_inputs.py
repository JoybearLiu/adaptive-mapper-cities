"""Check the 291 city profiles, missing entries and regional counts in the paper."""
from pathlib import Path
from collections import Counter
import csv
import numpy as np
from sklearn.impute import KNNImputer
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / "input" / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    profiles = rows("profiles.csv")
    regions = rows("city_regions.csv")
    included = [r for r in regions if r["id"]]
    excluded = [r for r in regions if not r["id"]]
    assert len(regions) == len({r["adcode"] for r in regions}) == 297
    assert len(included) == len(profiles) == 291
    assert sorted(int(r["excluded_missing_of_72"]) for r in excluded) == [11, 13, 15, 20, 24, 70]
    keys = [(str(i + 1), row["city"]) for i, row in enumerate(profiles)]
    for records in [included, profiles, rows("standardized.csv")]:
        assert [(r["id"], r["city"]) for r in records] == keys
    with np.load(ROOT / "sensitivity" / "inputs.npz", allow_pickle=False) as data:
        X = data["values"]
        assert np.array_equal(data["city_id"], np.arange(1, 292))
    missing = np.isnan(X)
    assert X.shape == (291, 72) and missing.sum() == 180
    assert missing.any(axis=1).sum() == 86 and missing.sum(axis=1).max() <= 7
    means, scales = np.nanmean(X, axis=0), np.nanstd(X, axis=0)
    Z = KNNImputer(n_neighbors=5, weights="uniform").fit_transform((X-means)/scales)
    restored = np.where(missing, Z*scales+means, X)
    fields = rows("profile_columns.csv")
    assert len(fields) == 18
    for item in fields:
        col = int(item["original_column"]) - 1
        assert list(np.flatnonzero(missing[:, col])+1) == list(map(int, item["imputed_city_ids"].split()))
        expected = [float(row[item["field"]]) for row in profiles]
        np.testing.assert_allclose(restored[:, col], expected, rtol=1e-11, atol=1e-9)
    print("Checked 291 retained cities, six exclusions, 180 missing observations and all 18 profile fields.")

    province = {int(r["id"]): r["province"] for r in included}
    nodes = {int(r["node"]): set(map(int, r["members"].split())) for r in rows("reference.csv")}
    union = nodes[10] | nodes[13]
    assert len(union) == 23 and len(nodes[10] & nodes[13]) == 11
    assert sum(province[i] in {"Hunan", "Guangdong", "Guangxi"} for i in union) == 19
    assert Counter(province[i] for i in nodes[13]-nodes[10]) == {"Guangdong": 5, "Guangxi": 5}
    assert len(nodes[62]) == 49 and len({province[i] for i in nodes[62]}) == 14
    assert Counter(province[i] for i in nodes[68]) == {
        "Jiangsu": 2, "Zhejiang": 1, "Fujian": 1, "Guangdong": 2}
    print("Regional checks passed for nodes 10, 13, 62 and 68.")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
