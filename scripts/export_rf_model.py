#!/usr/bin/env python3
"""Export a trained sklearn RandomForestClassifier to draven's text format.

Usage from the notebook (after `model.fit(...)`):

    import sys; sys.path.append("/home/ftomas/github/draven/scripts")
    from export_rf_model import export_rf
    export_rf(model, feature_cols, "correction_rf.txt", feature_set=2)

or from the shell with a joblib/pickle dump:

    python export_rf_model.py model.joblib correction_rf.txt 2

feature_set says which of the restored features the model was trained with,
and is written as the format version. A dump (--dump-overlaps-only) has all
of them; for a lower feature_set, set the columns above it to 0 (and their
derived and _rank_t columns accordingly) before training, as draven leaves
them 0 when it runs the model:

    1  none: longer/shorter_overhang_len, q/t_err, q/t_rep,
       diploid_jaccard_longer/shorter and jaccrad_non_extended all 0 (models
       trained on dumps from before these were restored)
    2  longer/shorter_overhang_len, q/t_err, q/t_rep (nearly free to compute)
    3  also diploid_jaccard_longer/shorter, the Jaccards of the extrapolated
       ends (costly: a 30-40 Mb chr18 subset needed ~2.9x the feature CPU time)
    4  also jaccrad_non_extended, a sampled Jaccard of the found span (costly)

draven checks that the feature names in the file match (in order) the
features it computes, see src/graph_constructor/overlap_selection.cpp.

Format (whitespace separated):

    DRAVEN_RF <feature_set>

    n_features <F>
    <feature name>            x F
    n_trees <T>
    tree <n_nodes>            x T, each followed by n_nodes lines:
    <left> <right> <feature> <threshold> <p_positive>

Leaves have left == right == -1 and p_positive is the leaf's
(class-weighted) fraction of the positive class, which is exactly what
sklearn's predict_proba averages over the trees. Internal nodes go left
when float32(x[feature]) <= threshold, as in sklearn.
"""

import sys

import numpy as np


def export_rf(model, feature_cols, path, feature_set=None):
    if feature_set not in (1, 2, 3, 4):
        raise ValueError(
            "pass feature_set 1-4: which restored features the model was "
            "trained with (see the module docstring); 1 for a model trained on "
            "an older dump where they were all 0")
    feature_cols = list(feature_cols)

    if model.n_features_in_ != len(feature_cols):
        raise ValueError(
            f"model has {model.n_features_in_} features, "
            f"feature_cols has {len(feature_cols)}")

    if hasattr(model, "feature_names_in_") and \
            list(model.feature_names_in_) != feature_cols:
        raise ValueError("feature_cols order differs from the training order")

    classes = list(model.classes_)
    if len(classes) != 2:
        raise ValueError(f"expected a binary classifier, got classes {classes}")
    pos = classes.index(True) if True in classes else 1

    with open(path, "w") as out:
        out.write(f"DRAVEN_RF {feature_set}\n")
        out.write(f"n_features {len(feature_cols)}\n")
        for name in feature_cols:
            out.write(f"{name}\n")

        out.write(f"n_trees {len(model.estimators_)}\n")
        for est in model.estimators_:
            tree = est.tree_
            value = tree.value[:, 0, :].astype(np.float64)
            total = value.sum(axis=1)
            total[total == 0] = 1.0
            p_pos = value[:, pos] / total

            out.write(f"tree {tree.node_count}\n")
            for n in range(tree.node_count):
                left = int(tree.children_left[n])
                right = int(tree.children_right[n])
                if left == -1:
                    out.write(f"-1 -1 -1 0 {p_pos[n]!r}\n")
                else:
                    out.write(f"{left} {right} {int(tree.feature[n])} "
                              f"{float(tree.threshold[n])!r} 0\n")


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[3] not in ("1", "2", "3", "4"):
        sys.exit("usage: export_rf_model.py <model.joblib> <out.txt> <feature_set 1-4>")

    import joblib

    model = joblib.load(sys.argv[1])
    if not hasattr(model, "feature_names_in_"):
        sys.exit("model was not fit on a DataFrame; call export_rf() with "
                 "the feature_cols list from the notebook instead")
    export_rf(model, model.feature_names_in_, sys.argv[2], int(sys.argv[3]))
    print(f"wrote {sys.argv[2]}")
