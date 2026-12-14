# LC averaging and tissue analysis

Open [the script index](SCRIPT_INDEX.md) to find any of the 94 original filenames. Every link opens the actual script or notebook. The folders group tasks by research question. You can run any command directly from this folder.

## Review existing results

If the intensity analysis is already on Ohio, start here. These commands read the existing results. The third one previews a viewer command without opening a window.

```bash
bash intensities/query_intensities.sh --list
bash intensities/query_intensities.sh MTw 1 --relative
bash viewers/view_images.sh --subjects 011 --images MTw:1,R1 --masks yes --dry-run
```

With FSLeyes available, run `bash viewers/view_final_masks.sh N10` to see the four masks. Replace `N10` with `011` for one participant. For the atlas and segmentation views, try `bash viewers/present_results.sh list`.

Open [plot_intensities.ipynb](intensities/plot_intensities.ipynb) to review the saved plots. The outputs in the notebook come from the original export. Run the cells in order to refresh them. The last two code cells write CSVs and may replace existing exports.

## Where to look

| Folder | What belongs here |
| --- | --- |
| [preprocessing](preprocessing/) | Align subject echoes, LC slabs and qMRI maps, then calculate group means and coverage. The pilot has its own folder. |
| [atlases](atlases/) | Registration and projection by atlas. The selected comparisons use [Bianciardi IIT 05](atlases/bianciardi/), [Edlow 03](atlases/edlow/) and [Shi via Edlow 03](atlases/shi/). [Adil](atlases/adil/) has a separate landmark workflow. |
| [segmentation](segmentation/) | ROI preparation, smoothing and class-count comparisons, broad raw and N4 fits, and the LC candidate union. |
| [tissue_masks](tissue_masks/) | Bounded and raw qMRI reference regions. The [full-Ye workflow](tissue_masks/raw_qmri/) supplies the masks for intensity analysis. |
| [intensities](intensities/) | Extract measurements, look up individual values and reproduce the four figures. |
| [viewers](viewers/) | Review masks, select images interactively or open presentation presets. |
| [maintenance](maintenance/) | Existing data migrations, archiving and deletion utilities. Unpacking this project requires none of them. |

Each file starts with its purpose, inputs, outputs, an example and its original name. Add `--help` to any Python or Bash task to inspect its usage. Keep the directory tree together so the scripts can find [paths.sh](paths.sh), [study.py](preprocessing/study.py) and their related builders.

## If you need to repeat an analysis

**Check first.** These examples inspect a single subject, the registered source images and the inputs for extraction. Choose the step relevant to your question. These are independent checks.

```bash
python3 preprocessing/align_echoes.py --subjects sub-004 --dry-run
python3 preprocessing/average_images.py check --images SRC
bash intensities/extract_intensities.sh check
```

**Group means.** Use [average_images.py](preprocessing/average_images.py) with `run --images SRC` for echoes. Compute the N10 PDw first-echo mean before aligning the qMRI maps. Select `run --images MPM` or `run --images LCslab` once the corresponding subject images exist. Use `run --progressive --images MTw:1` for the N01–N10 artifact test. Existing mean files are protected unless you explicitly request an overwrite.

**Masks.** The candidate union in `tissue_segmentation/final_mask` is used for further clustering. The intensity workflow uses `masks_Ye25_intersect_GM_WM_corrected` from the full-Ye experiment. For a methods review, follow [prepare the full crop](tissue_masks/raw_qmri/prepare_full_ye.sh), [build Ye25 alone](tissue_masks/raw_qmri/build_ye25_only.sh), [intersect Ye25 with GM](tissue_masks/raw_qmri/intersect_ye25_with_gm.sh) and [verify WM](tissue_masks/raw_qmri/verify_white_matter.sh). Only assign class IDs after inspecting the fitted classes. The extraction check expects the recorded GM 2, WM 4 and CSF 1 mapping and the original mask counts.

**Extraction.** When the check passes and a new analysis is needed, use `bash intensities/extract_intensities.sh run`. The output is a new `intensity_analysis` folder. Choose a different, unused `LC_INTENSITY_OUT` for a repeat analysis. The notebook and viewers read that same setting. The manifest contains absolute image paths, so keep the MRI files in place.

## Paths and software

The default data folder is `/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni`. The code can live elsewhere. Unzipping only creates a separate code folder. All images, atlas products, transforms and software remain external.

- Newer locations have priority for the same product. Subject inputs use `anat/AHEAD`, including `MPM/<map>`. The averaging and extraction scripts fall back to loose or flat files only when needed. Two matches at the same priority stop the check.
- Group means use `group_averages/SRC/<contrast>/N10`, `MPM/<map>/N10` and `LCslab/N10`, with corresponding N05 folders. The data folder spelling `Biancardi` is intentional.
- The full-Ye workflow reads the recorded broad experiment under `archive/20261202T161452242521Z_previous_experiments`. If it has moved, check `final_mask/archive_provenance.json` or set `LC_BROAD_FCM`. For a separate new broad fit use `LC_BROAD_BUILD_OUT`.
- To change locations, export `LC_BIDS_ROOT` and `LC_DISPLAY_ROOT` in the shell that launches the scripts or Jupyter. Bash loads [paths.sh](paths.sh) automatically. If you edit its defaults, run `source paths.sh` before starting Python or Jupyter.
- Use Bash on Linux and the existing Python environment with NumPy, NiBabel and SciPy. Plotting also uses Jupyter, pandas and Matplotlib. Registration and fitting require the corresponding FSL FLIRT, ANTs or Nighres environment. The container used for multichannel fitting needs `fuzzy_cmeans_multi`. Run shell steps that launch the container from the host.
- The 4V clipping step expects a pre-existing Allen–Ye–fourth-ventricle union, its 2 mm dilation and the original ROI. The preceding two-atlas union alone cannot supply those files.

**Keep experiments separate.** Files in `earlier`, `comparisons` and `pilot` reproduce alternative methods. There is no run-all order. Check the header before using a build, archive, promote, organize, cleanup or delete action. Some historical jobs move or replace earlier products.

## Verification

Syntax and help checks covered every standalone command. A synthetic NIfTI test exercised group averaging, the full-Ye mask steps, extraction, table queries and the notebook. All 15 CSV tables matched the original workflow on that test. The tests used local Python in place of the imaging container and previewed viewer commands. Full registration, fitting, interactive display and anatomical QC still require the lab data and software.
