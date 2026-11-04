#!/usr/bin/env python3
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import shap

from sklearn.model_selection import train_test_split, StratifiedKFold, cross_val_score
from sklearn.preprocessing import StandardScaler, label_binarize
from sklearn.feature_selection import VarianceThreshold
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (accuracy_score, confusion_matrix,
                             roc_auc_score, roc_curve, auc,
                             average_precision_score)
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from lightgbm import LGBMClassifier

THREADS = 8
INPUT = ("/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/tissue_ver3/Figures_scirpt/Figure4/ML_model/SpecificG4_single_gene_expression_matrix_allCell.tsv")
SHAP_MODELS = ["RandomForest", "LightGBM", "LogisticRegression", "ElasticNet"]

df = pd.read_csv(INPUT, sep="\t")
print("total G4:", len(df))
print(df["Tissue"].value_counts())

exclude = {"G4_ID", "Chr", "chr", "Start", "End", "start", "end",
           "Tissue", "Gene", "Distance"}
features = [c for c in df.columns
            if c not in exclude and pd.api.types.is_numeric_dtype(df[c])]
print("cell line number:", len(features))

X = df[features].apply(pd.to_numeric, errors="coerce").fillna(0)
y = df["Tissue"]

sel = VarianceThreshold(threshold=0.01)
X_f = sel.fit_transform(X)
features = np.array(features)[sel.get_support()]
X = pd.DataFrame(X_f, columns=features)
print("after variance filter:", len(features))

X_scale = StandardScaler().fit_transform(X)

classes = sorted(y.unique())
label_map = {c: i for i, c in enumerate(classes)}
y_num = y.map(label_map)
print(label_map)

X_train, X_test, y_train, y_test = train_test_split(
    X_scale, y_num, test_size=0.3, random_state=123, stratify=y_num)
y_test_bin = label_binarize(y_test, classes=range(len(classes)))

models = {
    "LogisticRegression": LogisticRegression(
        penalty="l2", C=1.0, multi_class="multinomial", solver="lbfgs",
        max_iter=1000, random_state=123, n_jobs=THREADS),
    "ElasticNet": LogisticRegression(
        penalty="elasticnet", l1_ratio=0.5, C=1.0, solver="saga",
        max_iter=500, tol=0.01, random_state=123, n_jobs=THREADS),
    "SVM": SVC(
        C=1.0, kernel="rbf", probability=True, random_state=123),
    "RandomForest": RandomForestClassifier(
        n_estimators=500, max_depth=8, max_features="sqrt",
        random_state=123, n_jobs=THREADS),
    "LightGBM": LGBMClassifier(
        objective="multiclass", num_class=len(classes),
        n_estimators=500, learning_rate=0.03, max_depth=5, num_leaves=15,
        reg_lambda=5, random_state=123, n_jobs=THREADS,
        num_threads=THREADS, verbose=-1),
}

cv = StratifiedKFold(n_splits=10, shuffle=True, random_state=123)
results = []

for name, model in models.items():
    print("\n" + name)
    cv_score = cross_val_score(model, X_train, y_train, cv=cv,
                               scoring="accuracy", n_jobs=THREADS)
    print("CV accuracy:", cv_score.mean())

    model.fit(X_train, y_train)
    pred = model.predict(X_test)
    prob = model.predict_proba(X_test)

    acc = accuracy_score(y_test, pred)
    auc_score = roc_auc_score(y_test, prob, multi_class="ovr", average="macro")
    auprc = average_precision_score(y_test_bin, prob, average="macro")
    print("Accuracy:", acc)
    print("AUC:", auc_score)
    print("AUPRC:", auprc)
    print(confusion_matrix(y_test, pred))

    results.append([name, cv_score.mean(), acc, auc_score, auprc])

    plt.figure(figsize=(7, 6))
    for i, cls in enumerate(classes):
        fpr, tpr, _ = roc_curve(y_test_bin[:, i], prob[:, i])
        plt.plot(fpr, tpr, label="%s: %.2f" % (cls, auc(fpr, tpr)))
    plt.plot([0, 1], [0, 1], "--", color="gray")
    plt.xlim([-0.02, 1.02])
    plt.ylim([-0.02, 1.02])
    plt.xlabel("False Positive Rate")
    plt.ylabel("True Positive Rate")
    plt.title(name + " ROC")
    plt.legend(loc="lower right")
    plt.tight_layout()
    plt.savefig(name + "_ROC.pdf", dpi=300)
    plt.close()

    if name in SHAP_MODELS:
        print("shap:", name)
        shap_X = X_test[:min(1000, len(X_test))]
        if name in ("RandomForest", "LightGBM"):
            explainer = shap.TreeExplainer(model)
        else:
            explainer = shap.LinearExplainer(model, X_train)
        shap_values = explainer.shap_values(shap_X)

        if isinstance(shap_values, list):
            shap_array = shap_values
        elif len(shap_values.shape) == 3:
            shap_array = [shap_values[:, :, i] for i in range(shap_values.shape[2])]
        else:
            shap_array = [shap_values]

        for i, cls in enumerate(classes):
            if i >= len(shap_array):
                continue
            importance = np.abs(shap_array[i]).mean(axis=0)
            shap_df = pd.DataFrame({"CellLine": features, "SHAP": importance}) \
                        .sort_values("SHAP", ascending=False)
            shap_df.to_csv("%s_%s_SHAP.tsv" % (name, cls), sep="\t", index=False)

            plt.figure(figsize=(8, 5))
            top = shap_df.head(20)
            plt.barh(top["CellLine"], top["SHAP"])
            plt.gca().invert_yaxis()
            plt.xlabel("Mean |SHAP|")
            plt.title("%s %s Feature Importance" % (name, cls))
            plt.tight_layout()
            plt.savefig("%s_%s_SHAP.pdf" % (name, cls), dpi=300)
            plt.close()

result = pd.DataFrame(results,
                      columns=["Model", "CV_accuracy", "Test_accuracy",
                               "Macro_AUC", "Macro_AUPRC"])
result.to_csv("Model_performance.tsv", sep="\t", index=False)
print("\nAll Done!")
print(result)