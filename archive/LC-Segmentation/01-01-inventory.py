#!/usr/bin/env python3
"""Read-only inventory of HISTOPARK NIfTI/JSON data.

All generated outputs are RESTRICTED to:
    /data/u_kimn_software/LC-Segmentation/

The /data/pt_03187 source tree is read only: no files or folders are created,
changed, or deleted there.

Requires Python 3, numpy, nibabel. Reads only NIfTI headers, not voxel arrays.
"""
import argparse
import csv
import json
import re
from collections import defaultdict
from itertools import product
from pathlib import Path

try:
    import nibabel as nib
    import numpy as np
except ImportError as e:
    raise SystemExit("Missing nibabel/numpy. Ask about the site's Python environment or install nibabel in a personal environment.\n" + str(e))

BASE = Path('/data/pt_03187/data/in_vivo/bids')
DEFAULT_RAW = BASE / 'sub-011/ses-02/anat'
DEFAULT_PROC = BASE / 'derivatives/LORAKS/derivatives/LCPCA_distCorr/sub-011/ses-02/anat'
PERSONAL_ROOT = Path('/data/u_kimn_software/LC-Segmentation')
DEFAULT_OUT = PERSONAL_ROOT / 'inventory'
OUTPUT_NAMES = ('inventory_images.csv', 'inventory_summary.csv', 'qmap_candidates.csv', 'manual_checks.txt')
MAP_NAME = re.compile(r'(R1map|R2map|R2starmap|R2star|R2prime|R2primeMap|T1map|T2map|T2starmap|PDmap|MTsat|MTRmap|Chimap|QSM)', re.I)


def image_files(folder):
    if not folder.is_dir():
        print(f'WARNING: no such folder: {folder}')
        return []
    return sorted(f for f in folder.iterdir() if f.is_file() and (f.name.endswith('.nii') or f.name.endswith('.nii.gz')))


def sidecar_for(image):
    name = image.name[:-7] if image.name.endswith('.nii.gz') else image.name[:-4]
    return image.with_name(name + '.json')


def entity(name, key):
    match = re.search(r'(?:^|_)' + re.escape(key) + r'-([^_]+)', name)
    return match.group(1) if match else ''


def series_type(name):
    if 'chunk-LCslab' in name: return 'LC slab'
    a = entity(name, 'acq')
    if a: return a
    if '_MESE.' in name or '_MESE_' in name: return 'MESE'
    if '_MEGRE.' in name or '_MEGRE_' in name: return 'MEGRE'
    return 'other / verify'


def fnumber(obj):
    try:
        if isinstance(obj, (list, dict, bool)): return None
        return float(obj)
    except (TypeError, ValueError):
        return None


def mm3(v):
    return ' x '.join(f'{x:.4g}' for x in v)


def geometry(file):
    try:
        img = nib.load(str(file))  # loads only header, not voxel data
        shape = img.shape
        if len(shape) < 3: raise ValueError('not a 3D NIfTI')
        zooms = img.header.get_zooms()[:3]
        fov = [int(shape[i])*float(zooms[i]) for i in range(3)]
        corners = np.array(list(product(*[(-0.5, float(shape[i])-.5) for i in range(3)])))
        xyz = nib.affines.apply_affine(img.affine, corners)
        return {
            'dimensions': ' x '.join(str(v) for v in shape),
            'voxel_mm': mm3(zooms),
            'nominal_fov_mm': mm3(fov),
            'orientation_axcodes': ''.join(nib.aff2axcodes(img.affine)),
            'world_bbox_mm': '; '.join(f'{axis}={xyz[:,i].min():.1f}..{xyz[:,i].max():.1f}' for i,axis in enumerate('xyz')),
            'sform_code': int(img.header['sform_code']),
            'qform_code': int(img.header['qform_code']),
            'affine': np.array2string(img.affine, precision=5, separator=', '),
            'geometry_error': '',
        }
    except Exception as ex:
        return {key: '' for key in ['dimensions','voxel_mm','nominal_fov_mm','orientation_axcodes','world_bbox_mm','sform_code','qform_code','affine']} | {'geometry_error': str(ex)}


def write_csv(path, rows, headers):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=headers, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', type=Path, default=DEFAULT_RAW)
    parser.add_argument('--processed', type=Path, default=DEFAULT_PROC)
    parser.add_argument('--extra-dir', type=Path, action='append', default=[], help='Optional additional directory containing derived qMRI maps (can repeat)')
    parser.add_argument('--out', type=Path, default=DEFAULT_OUT,
                        help=f'Output directory (must be inside {PERSONAL_ROOT}); default: {DEFAULT_OUT}')
    args = parser.parse_args()

    # Fail BEFORE creating anything if --out points outside the personal folder.
    # resolve() also guards against symlinks that redirect output into the study tree.
    root_resolved = PERSONAL_ROOT.resolve()
    out_resolved = args.out.resolve()
    if not out_resolved.is_relative_to(root_resolved):
        parser.error(f'Refusing to write outside personal folder: {PERSONAL_ROOT} (requested: {args.out})')
    if root_resolved.is_relative_to(BASE.resolve()):
        parser.error('Personal folder resolves into study data; refusing to write.')
    for name in OUTPUT_NAMES:
        dest = (args.out / name).resolve()
        if not dest.is_relative_to(root_resolved):
            parser.error(f'Output {name} resolves outside personal folder; refusing to write.')
    args.out.mkdir(parents=True, exist_ok=True)
    rows=[]
    for label, folder in [('raw_BIDS', args.raw), ('LORAKS_LCPCA_distCorr', args.processed)] + [(f'extra_{i}',p) for i,p in enumerate(args.extra_dir,1)]:
        for file in image_files(folder):
            js = sidecar_for(file)
            try:
                meta = json.loads(js.read_text()) if js.exists() else {}
            except (OSError, ValueError) as ex:
                print('WARNING: cannot parse', js, str(ex))
                meta = {}
            te = fnumber(meta.get('EchoTime'))
            tr_exc = fnumber(meta.get('RepetitionTimeExcitation'))
            tr = fnumber(meta.get('RepetitionTime'))
            tr_prep = fnumber(meta.get('RepetitionTimePreparation'))
            name = file.name
            acq = series_type(name)
            is_map = bool(MAP_NAME.search(name)) and not bool(re.search(r'_(MPM|MEGRE|MESE|MTR)\.nii(?:\.gz)?$',name))
            row = dict(
                source=label, subject=entity(name,'sub'), session=entity(name,'ses'),
                site_verified='NO – check study site/ID crosswalk',
                institution_json=meta.get('InstitutionName',''),
                image_file=name, image_path=str(file), json_path=str(js) if js.exists() else 'MISSING: direct sidecar (check BIDS inheritance)',
                acquisition=acq, run=entity(name,'run'), echo_index=entity(name,'echo'),
                flip_index=entity(name,'flip'), mt_setting=entity(name,'mt'), part=entity(name,'part'),
                TE_ms=round(te*1000,5) if te is not None else '',
                TR_excitation_ms=round(tr_exc*1000,5) if tr_exc is not None else '',
                TR_ms=round(tr*1000,5) if tr is not None else '',
                TR_preparation_ms=round(tr_prep*1000,5) if tr_prep is not None else '',
                flip_angle_deg=meta.get('FlipAngle',''), field_T=meta.get('MagneticFieldStrength',''),
                protocol=meta.get('ProtocolName',''), series_description=meta.get('SeriesDescription',''),
                MTState=meta.get('MTState',''),
                reconstruction_label=entity(name,'rec') or ('scanner-derived / verify' if label=='raw_BIDS' else 'not specified'),
                processing_labels='+'.join(re.findall(r'desc-([^_]+)',name)),
                processing_verified='NO – verify with pipeline documentation',
                is_qmap='yes' if is_map else 'no',
                map_units=meta.get('Units','NOT VERIFIED') if is_map else '',
                space_label=entity(name,'space') or ('NOT SPECIFIED' if is_map else ''),
                reference_space_verified='NO – verify header AND anatomical alignment' if is_map else '',
                coverage_verified='NO – visually inspect brainstem/LC coverage',
            )
            row.update(geometry(file))
            rows.append(row)
    if not rows:
        raise SystemExit('No NIfTI files found in supplied directories.')
    columns = list(rows[0].keys())
    write_csv(args.out/'inventory_images.csv', rows, columns)

    # One summary per acquisition and source, avoiding phase duplicates.
    groups=defaultdict(list)
    for r in rows:
        if r['is_qmap']=='yes': continue
        groups[(r['source'],r['acquisition'],r['run'],r['mt_setting'],r['part'])].append(r)
    summary=[]
    for (source, acq, run, mt, part), rr in sorted(groups.items()):
        representative=rr[0]
        summary.append(dict(source=source,acquisition=acq,run=run,mt_setting=mt,part=part,
                            count_images=len(rr),echo_indices=', '.join(sorted(set(r['echo_index'] for r in rr if r['echo_index']))),
                            echo_times_ms=', '.join(str(r['TE_ms']) for r in sorted(rr,key=lambda r: r['echo_index']) if r['TE_ms']!=''),
                            TR_excitation_ms=representative['TR_excitation_ms'],TR_ms=representative['TR_ms'],
                            flip_angle_deg=representative['flip_angle_deg'],voxel_mm=representative['voxel_mm'],
                            dimensions=representative['dimensions'],nominal_fov_mm=representative['nominal_fov_mm'],
                            world_bbox_mm=representative['world_bbox_mm'],processing_labels=representative['processing_labels'],
                            anatomical_coverage='VERIFY VISUALLY',verified_site='VERIFY STUDY CROSSWALK'))
    write_csv(args.out/'inventory_summary.csv',summary,list(summary[0].keys()) if summary else ['source','acquisition'])
    maps=[r for r in rows if r['is_qmap']=='yes']
    write_csv(args.out/'qmap_candidates.csv',maps,columns)
    notes=(
        'HISTOPARK subject-level inventory – checks still required\n'
        '1. Verify acquisition SITE and unique participant ID with the HISTOPARK site crosswalk; a folder name is insufficient.\n'
        '2. Compare PDw processed echoes with both original PDw runs; processed run identity is unspecified.\n'
        '3. Check any missing TE/TR/flip values in BIDS-inherited metadata and acquisition documentation.\n'
        '4. Confirm LORAKS, LCPCA and distortion correction history with actual pipeline records; filenames alone are not proof.\n'
        '5. Open LC slab and PDw to verify anatomy and coverage; numeric FOV/world bounds do not establish LC coverage.\n'
        '6. Inspect derived map sidecars and fitting scripts to verify units and scaling. Matching affine does not prove coregistration.\n'
        '7. qmap_candidates.csv includes only directories you passed; an empty file does not mean no maps exist elsewhere.\n'
    )
    (args.out/'manual_checks.txt').write_text(notes)
    print('Wrote:', *(str(p) for p in [args.out/'inventory_images.csv',args.out/'inventory_summary.csv',args.out/'qmap_candidates.csv',args.out/'manual_checks.txt']), sep='\n  ')
    print(f'Inspected {len(rows)} NIfTI images, identified {len(maps)} map candidates in scanned folders.')

if __name__=='__main__': main()
