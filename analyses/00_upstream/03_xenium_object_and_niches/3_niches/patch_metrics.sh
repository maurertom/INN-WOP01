#!/bin/bash
# Patch NicheCompass metrics.py: NaN edge probabilities set to 0.5 before the AUROC.
#     conda activate nichecompass && bash patch_metrics.sh

echo "Patching NicheCompass metrics.py"

METRICS_FILE=$(python -c "import nichecompass.train.metrics; print(nichecompass.train.metrics.__file__)")
echo "Found: $METRICS_FILE"

if grep -q "nan_to_num" "$METRICS_FILE"; then
    echo "Already patched, nothing to do."
    exit 0
fi

cp "$METRICS_FILE" "${METRICS_FILE}.backup"
echo "Backup: ${METRICS_FILE}.backup"

python -c "
f = '$METRICS_FILE'
with open(f, 'r') as fh:
    content = fh.read()
old = 'eval_dict[\"auroc_score\"] = skm.roc_auc_score(edge_labels, edge_recon_probs)'
new = 'edge_recon_probs = np.nan_to_num(edge_recon_probs, nan=0.5)  # NaN safety net\n    eval_dict[\"auroc_score\"] = skm.roc_auc_score(edge_labels, edge_recon_probs)'
if old not in content:
    print('ERROR: target line not found')
    exit(1)
content = content.replace(old, new)
with open(f, 'w') as fh:
    fh.write(content)
print('PATCHED OK')
"

if grep -q "nan_to_num" "$METRICS_FILE"; then
    echo "Patch applied"
else
    echo "ERROR: patch failed, restoring backup"
    cp "${METRICS_FILE}.backup" "$METRICS_FILE"
    exit 1
fi