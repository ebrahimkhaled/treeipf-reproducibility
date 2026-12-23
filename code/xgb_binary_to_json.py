# reads the old binary format of XGBoost (before version 3.1) without XGBoost and writes the
# parts that TreeIPF needs as JSON, in the layout of xgb.save("model.json")
#
# usage: python -I xgb_binary_to_json.py <model> <json> [comma-separated predictor names]
# layout: "binf", learner parameters (136 bytes), two strings, booster parameters (160 bytes),
# then per tree: tree parameters (148 bytes), nodes (20 bytes each), node statistics (16 bytes each)
import json
import struct
import sys

b = open(sys.argv[1], "rb").read()
p = 4 if b[:4] == b"binf" else 0


def take(fmt):
    global p
    v = struct.unpack_from("<" + fmt, b, p)
    p += struct.calcsize("<" + fmt)
    return v


def string():
    global p
    n = take("Q")[0]
    s = b[p:p + n]
    p += n
    return s.decode("utf-8", "replace")


base_score, n_feat, n_class, extra, metrics, major, minor, n_target = take("fIiiiIII")
take("26i")
objective, booster = string(), string()
n_trees, _, _, _, _, n_group, _ = take("iiiiqii")
take("32i")
trees = []
for _ in range(n_trees):
    _, n_nodes, n_deleted, max_depth, _, _ = take("6i")
    take("31i")
    nodes = [take("iiiIf") for _ in range(n_nodes)]
    stats = [take("fffi") for _ in range(n_nodes)]
    # pruning leaves deleted nodes in the arrays: keep the nodes that the root can reach
    keep, todo = [], [0]
    while todo:
        k = todo.pop(0)
        keep.append(k)
        if nodes[k][1] >= 0:
            todo += [nodes[k][1], nodes[k][2]]
    if len(keep) != n_nodes - n_deleted:
        raise SystemExit("node count does not add up")
    new = {k: i for i, k in enumerate(keep)}
    nodes = [(0, new.get(nodes[k][1], -1), new.get(nodes[k][2], -1), nodes[k][3], nodes[k][4]) for k in keep]
    stats = [stats[k] for k in keep]
    trees.append({
        "left_children": [n[1] for n in nodes],
        "right_children": [n[2] for n in nodes],
        "split_indices": [n[3] & 0x7FFFFFFF if n[1] >= 0 else 0 for n in nodes],
        "default_left": [n[3] >> 31 for n in nodes],
        "split_conditions": [n[4] for n in nodes],
        "sum_hessian": [s[1] for s in stats],
    })
take(f"{n_trees}i")
attributes = {}
if extra:
    for _ in range(take("Q")[0]):
        k = string()
        attributes[k] = string()
names = sys.argv[3].split(",") if len(sys.argv) > 3 else [f"f{i}" for i in range(n_feat)]
out = {"version": [major, minor, 0], "learner": {
    "objective": {"name": objective}, "attributes": {k: v[:2000] for k, v in attributes.items()},
    "learner_model_param": {"base_score": repr(base_score), "num_feature": str(n_feat)},
    "feature_names": names, "gradient_booster": {"model": {"trees": trees}}}}
json.dump(out, open(sys.argv[2], "w"))
print("version", major, minor, "|", objective, booster, "| base score", base_score, "|", n_feat, "predictors |", n_trees, "trees | bytes left", len(b) - p)
print("root covers:", [round(t["sum_hessian"][0], 2) for t in trees[:4]], "| nodes per tree:", sum(len(t["left_children"]) for t in trees) / n_trees)
print("attributes:", {k: v[:700] for k, v in attributes.items()})
