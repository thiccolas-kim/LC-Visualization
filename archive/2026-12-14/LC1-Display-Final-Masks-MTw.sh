#!/usr/bin/env bash
# Read-only viewer of the exact corrected masks used by script 84.
set -euo pipefail
ROOT=${LC_DISPLAY_ROOT:-/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni}
EXP=${LC_RAW_REFERENCE_OUT:-$ROOT/group_averages/tissue_segmentation/tissue_characterization/FCM_Broad_Raw_qMRI_K4_Local_FullYe}
OUT=${LC_INTENSITY_OUT:-$EXP/intensity_analysis}
MASKS=${LC_INTENSITY_MASKS:-$EXP/masks_Ye25_intersect_GM_WM_corrected}
# Prefer the mask location and exact source image recorded by extraction.
# Check the recorded hashes so a later edited mask cannot silently be substituted.
exec python3 -c "$(cat <<'PY'
import csv, hashlib, json, os, sys
from pathlib import Path
if len(sys.argv)>4: raise SystemExit('Usage: 86_LC-Display-Final-Masks-MTw.sh [N10|sub-004|004]')
out, default_mask = map(Path,sys.argv[1:3])
entity=sys.argv[3] if len(sys.argv)>3 else 'N10'
if entity.isdigit(): entity=f'sub-{int(entity):03d}'
if entity.lower()=='n10': entity='N10'
meta=json.loads((out/'manifest.json').read_text())
maskdir=Path(meta['mask_directory'])
if os.environ.get('LC_INTENSITY_MASKS') and maskdir.resolve()!=default_mask.resolve(): raise SystemExit('Mask override disagrees with extraction manifest')
with (out/'image_inventory.csv').open() as f:
    rows=[r for r in csv.DictReader(f) if r['entity']==entity and r['family']=='SRC' and r['contrast']=='MTw' and int(r['echo_number'] or 0)==1 and r['status']=='ready']
if len(rows)!=1: raise SystemExit(f'Expected exactly one ready MTw echo 1 for {entity}; found {len(rows)}')
p=Path(rows[0]['path'])
if not p.is_file(): raise SystemExit(f'Image missing: {p}')
args=['-s','default','-hc','-izv','-wl','4.086349','-38.37062','-24.5','-xz','1800','-yz','1800','-zz','1800',str(p),'-ot','volume','-n',f'{entity} | MTw echo 01']
if entity=='N10': args+=['-dr','750','950']
for name,label,rgb in [('GM.nii.gz','GM',['.15','.7','.3']),('WM.nii.gz','WM',['.75','.15','.85']),('CSF.nii.gz','CSF',['.6','.9','.15']),('LC_Ye25.nii.gz','LC | Ye25 intersect GM',['1','0','0'])]:
    p=maskdir/name
    if not p.is_file(): raise SystemExit(f'Missing mask: {p}')
    if hashlib.sha256(p.read_bytes()).hexdigest()!=meta['mask_sha256'].get(name): raise SystemExit(f'Mask hash differs from extraction: {p}')
    args += [str(p),'-ot','mask','-mc',*rgb,'-t','.5','1','-a','65','-n',label]
print(f'Background: {entity} MTw echo 01\nMasks: {maskdir}',flush=True)
exe=os.environ.get('FSLEYES_BIN','fsleyes'); os.execvp(exe,[exe,*args])
PY
)" "$OUT" "$MASKS" "$@"
