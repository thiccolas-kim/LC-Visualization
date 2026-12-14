# Script index

Search this page for any original filename or task. Each filename in the first column opens the current code. Commands in the [project guide](README.md) start in the extracted folder.

The 94 originals map to 85 Python and Bash commands and one notebook. [paths.sh](paths.sh) and [study.py](preprocessing/study.py) contain shared settings.

## preprocessing

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [align_echoes.py](preprocessing/align_echoes.py) | Register magnitude echoes to AHEAD. | `01_Echoes-to-AHEAD.py` |
| [align_slabs.py](preprocessing/align_slabs.py) | Place both LC slab acquisitions on the AHEAD grid. | `06_Slabs-to-AHEAD.py` |
| [align_maps.py](preprocessing/align_maps.py) | Resample original qMRI maps using the Nighres mappings. | `09_MPM-to-AHEAD.py` |
| [average_images.py](preprocessing/average_images.py) | Compute fixed N05 and N10 means, voxel coverage and subject lists. | `03_Average-Echoes.py` → `--images SRC`<br>`04_Artifact-Test.py` → `--progressive --images MTw:1`<br>`08_Average-LCslab.py` → `--images LCslab`<br>`10_Average-MPM-AHEAD.py` → `--images MPM` |
| [render_echo_means.sh](preprocessing/render_echo_means.sh) | Render matched FSLeyes screenshots of group echo means. | `05_Photograph.sh` |

## preprocessing/pilot

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [test_mtw_groups.py](preprocessing/pilot/test_mtw_groups.py) | Explore MTw echo one with groups of 5, 10 and 15 eligible subjects. | `02_Average-Test-MTw.py` |

## atlases/bianciardi

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [register_global_rigid.sh](atlases/bianciardi/register_global_rigid.sh) | Align the IIT template globally to AHEAD R1. | `37_Bianciardi-IIT-Global-Rigid.sh` |
| [register_brainstem_linear.sh](atlases/bianciardi/register_brainstem_linear.sh) | Compare local linear fits initialized by the global rigid transform. | `38_Bianciardi-IIT-Brainstem-Linear.sh` |
| [register_brainstem_syn.sh](atlases/bianciardi/register_brainstem_syn.sh) | Compare brainstem SyN contrast weights and inspect deformation QC. | `39_Bianciardi-IIT-Brainstem-SyN-plus08.sh` → `includes 08`<br>`39_Bianciardi-IIT-Brainstem-SyN.sh` → `01 to 06` |
| [retain_selected_atlas.sh](atlases/bianciardi/retain_selected_atlas.sh) | Project the selected IIT experiment 05 and preview retention of its dependencies. | `47_Consolidate-Bianciardi-Experiment05.sh` |
| [view_registration.sh](atlases/bianciardi/view_registration.sh) | Review IIT reference images, registration stages and atlas overlays. | `47_Display-Bianciardi-Registration.sh` |

## atlases/bianciardi/comparisons

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [syn_anatomical_mask.sh](atlases/bianciardi/comparisons/syn_anatomical_mask.sh) | Test SyN using the clipped Allen, Ye and fourth-ventricle mask. | `40_Bianciardi-IIT-SyN-Anatomical-Mask.sh` |
| [syn_expanded_mask.sh](atlases/bianciardi/comparisons/syn_expanded_mask.sh) | Test SyN with an anatomical metric mask expanded by about one third. | `41_Bianciardi-IIT-SyN-Expanded-Mask.sh` |
| [syn_large_mask.sh](atlases/bianciardi/comparisons/syn_large_mask.sh) | Test the separately prepared 200 percent expansion of the metric mask. | `42_Bianciardi-IIT-SyN-Expanded200pct.sh` |
| [project_nuclei.sh](atlases/bianciardi/comparisons/project_nuclei.sh) | Project LC, IC and SN for comparison across IIT fits. | `45_Project-Bianciardi-LC-IC-SN-Comparison.sh` |
| [view_nuclei.sh](atlases/bianciardi/comparisons/view_nuclei.sh) | Compare the three projected nuclei at a shared threshold. | `46_Display-Bianciardi-LC-IC-SN-Comparison.sh` |

## atlases/bianciardi/earlier

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [register_affine_syn.sh](atlases/bianciardi/earlier/register_affine_syn.sh) | Reproduce the original IIT affine initialization and six SyN refinements. | `33_Register-Bianciardi-IIT-to-AHEAD.sh` |
| [transform_probabilities.sh](atlases/bianciardi/earlier/transform_probabilities.sh) | Apply the earlier IIT transform to the native probabilistic labels. | `34_Transform-Bianciardi-IIT-Atlas.sh` |
| [compile_multicontrast.sh](atlases/bianciardi/earlier/compile_multicontrast.sh) | Compile the early multicontrast probability maps for FSLeyes. | `35_Compile-Display-Bianciardi-IIT.sh` |

## atlases/edlow

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [register_global_rigid.sh](atlases/edlow/register_global_rigid.sh) | Register the 2009c template to AHEAD R1 using a global rigid fit. | `48_Edlow-2009c-Global-Rigid.sh` |
| [register_brainstem_linear.sh](atlases/edlow/register_brainstem_linear.sh) | Fit regional Edlow transforms on a shared brainstem crop. | `49_Edlow-2009c-Brainstem-Linear.sh` |
| [register_brainstem_syn.sh](atlases/edlow/register_brainstem_syn.sh) | Evaluate local SyN fits for the Edlow 2009c atlas. | `50_Edlow-2009c-Brainstem-SyN.sh` |
| [project_labels.sh](atlases/edlow/project_labels.sh) | Apply Edlow experiment 03 to native categorical labels. | `51_Edlow-Project-Final-Five.sh` |
| [report_references.py](atlases/edlow/report_references.py) | Document the actual template and reference grids. | `TDFDF.py` |

## atlases/shi

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [project_via_edlow.sh](atlases/shi/project_via_edlow.sh) | Transfer Shi probability maps through the selected Edlow fit. | `53_Shi-Project-Edlow03.sh` |
| [compile_tracts.sh](atlases/shi/compile_tracts.sh) | Build and inspect the five Shi tract groups. | `54_Compile-Display-Shi-Edlow03.sh` |

## atlases/adil

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [prepare_native.sh](atlases/adil/prepare_native.sh) | Inspect the Adil source volumes and prepare native NIfTIs. | `55_Adil-Prepare-Native-inplace.sh` |
| [verify_native.sh](atlases/adil/verify_native.sh) | Verify the Adil conversions against the source volumes. | `55b_Adil-Verify-Native.sh` |
| [initialize_landmarks.sh](atlases/adil/initialize_landmarks.sh) | Fit a rigid initialization from paired landmarks. | `56_Adil-Landmark-Initialization.sh` |

## atlases/earlier

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [register_to_mtw.py](atlases/earlier/register_to_mtw.py) | Reproduce independent atlas registrations to the N10 MTw grid. | `14_Register-Atlases.py` |
| [inspect_edlow_alignment.py](atlases/earlier/inspect_edlow_alignment.py) | Check original Edlow orientation and alignment against N10 MTw. | `15_Edlow-Registration-QC_updated.py` |
| [promote_edlow_rigid.py](atlases/earlier/promote_edlow_rigid.py) | Review replacement of an earlier Edlow registration with the rigid result. | `16_Promote-Edlow-Rigid.py` |
| [compare_edlow_similarity.py](atlases/earlier/compare_edlow_similarity.py) | Test an earlier Edlow brainstem similarity correction. | `17_Edlow-Brainstem-Similarity_fixed.py` |
| [compare_edlow_syn.py](atlases/earlier/compare_edlow_syn.py) | Test an earlier rigid-initialized Edlow SyN refinement. | `18_Edlow-Brainstem-SyN.py` |
| [promote_shi_transfer.py](atlases/earlier/promote_shi_transfer.py) | Review the earlier Shi transfer and threshold change. | `22_Promote-Shi-Edlow-Transfer.py` |
| [build_registered_overlays.py](atlases/earlier/build_registered_overlays.py) | Build registered FSLeyes overlays with shared anatomical colors. | `11_Build-Display-Atlases.py` |
| [organize_lc_overlays.py](atlases/earlier/organize_lc_overlays.py) | Separate whole-atlas displays from LC-only overlays. | `12_Build-LC-Atlases.py` |
| [build_display_library.py](atlases/earlier/build_display_library.py) | Organize registered and raw atlas overlays and build display helpers. | `13_Build-Organize-Display-Atlases.py` |
| [rebuild_bianciardi.py](atlases/earlier/rebuild_bianciardi.py) | Rebuild the two Bianciardi threshold displays only. | `19_rebuild-biancardi-display_only.py` |
| [rebuild_both_atlases.py](atlases/earlier/rebuild_both_atlases.py) | Rebuild the paired Bianciardi and Edlow displays. | `19_rebuild-biancardi-edlow.py` |
| [audit_bianciardi_lc.py](atlases/earlier/audit_bianciardi_lc.py) | Audit LC labels in registered and combined Bianciardi volumes. | `20_diagnose_bianciardi_lc.py` |
| [match_bianciardi_colors.py](atlases/earlier/match_bianciardi_colors.py) | Apply the shared anatomical colors to the Bianciardi displays. | `21_fix_bianciardi_common_colors.py` |
| [view_atlas_library.sh](atlases/earlier/view_atlas_library.sh) | Inspect the earlier registered and raw display library. | `2026-11-20_display.sh` |

## segmentation/roi

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [combine_allen_ye.sh](segmentation/roi/combine_allen_ye.sh) | Combine Allen brainstem and Ye LC masks and dilate by 2 mm. | `23_Create-Allen-Ye-ROI.sh` |
| [clip_roi_with_ventricle.sh](segmentation/roi/clip_roi_with_ventricle.sh) | Clip the pre-existing Allen, Ye and fourth-ventricle union to the original FCM box. | `24_Clip-Allen-Ye-4V-ROI.sh` |

## segmentation/parameter_sweep

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [fit_three_classes.sh](segmentation/parameter_sweep/fit_three_classes.sh) | Fit the three-class R1, MTsat and PD baseline. | `25_FCM-R1-MTsat-PD-Allen-Ye-4V.sh` |
| [compare_contrasts.sh](segmentation/parameter_sweep/compare_contrasts.sh) | Compare FCM contrast combinations inside the same ROI. | `26_FCM-Contrast-Comparison-Allen-Ye-4V.sh` |
| [group_by_class_count.sh](segmentation/parameter_sweep/group_by_class_count.sh) | Preview grouping the early FCM outputs by cluster count. | `27_Organize-FCM-By-Cluster-Count.sh` |
| [fit_four_classes.sh](segmentation/parameter_sweep/fit_four_classes.sh) | Compare four classes on the original three-class inputs. | `28_FCM-R1-MTsat-PD-4Groups.sh` |
| [sweep_smoothing.sh](segmentation/parameter_sweep/sweep_smoothing.sh) | Compare class counts and smoothing with fixed inputs. | `29_FCM-Cluster-Smoothing-Sweep.sh` |
| [view_smoothing.sh](segmentation/parameter_sweep/view_smoothing.sh) | Inspect the parameter sweep in FSLeyes. | `30_Display-FCM-Cluster-Smoothing-Sweep.sh` |
| [validate_four_classes.sh](segmentation/parameter_sweep/validate_four_classes.sh) | Evaluate smoothing, anatomical overlap and high-membership voxels at K=4. | `31_FCM-Four-Cluster-Validation.sh` |
| [view_validation.sh](segmentation/parameter_sweep/view_validation.sh) | Review four-class smoothing and confidence overlays. | `32_Display-FCM-Four-Cluster-Validation.sh` |
| [prepare_presentation.sh](segmentation/parameter_sweep/prepare_presentation.sh) | Build matched FCM examples for a presentation. | `32_FCM-Presentation-Comparison.sh` |

## segmentation/broad_fcm

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [fit_raw_and_n4.sh](segmentation/broad_fcm/fit_raw_and_n4.sh) | Compare raw and N4-corrected channels in the broad ROI. | `48_N4-FCM-Segmentation.sh` |
| [view_four_classes.sh](segmentation/broad_fcm/view_four_classes.sh) | Inspect four-class results from the broad experiment. | `57_Display-N4-FCM-Four-Groups.sh` |
| [test_five_classes.sh](segmentation/broad_fcm/test_five_classes.sh) | Repeat the N4 All7 comparison at K=5. | `58_FCM-N4-All7-Five-Groups.sh` |

## segmentation/candidate_mask

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [compare_cluster_with_slabs.sh](segmentation/candidate_mask/compare_cluster_with_slabs.sh) | Compare N4 qMRI cluster 2 with the two LC slab acquisitions. | `59_Cluster2-LCslab-Mask.sh` |
| [expand_cluster_ten_percent.sh](segmentation/candidate_mask/expand_cluster_ten_percent.sh) | Rebuild the cluster-2 expansion with a 10 percent target. | `60_Cluster2-Rebuild-10Percent.sh` |
| [expand_cluster_fifteen_percent.sh](segmentation/candidate_mask/expand_cluster_fifteen_percent.sh) | Rebuild the cluster-2 expansion with a 15 percent target. | `62_Cluster2-Rebuild-15Percent.sh` |
| [union_with_expanded_ye.sh](segmentation/candidate_mask/union_with_expanded_ye.sh) | Combine the 15 percent cluster expansion with Ye expanded by 20 percent. | `63_Cluster2-Ye20-Union.sh` |
| [retain_candidate_union.sh](segmentation/candidate_mask/retain_candidate_union.sh) | Preview retention of the selected LC candidate union. | `64_Consolidate-Final-LC-Mask.sh` |
| [fit_candidate_classes.sh](segmentation/candidate_mask/fit_candidate_classes.sh) | Fit K=2 through K=5 inside the retained candidate mask. | `66_FCM-Final-LC-Mask-All9.sh` → `all9`<br>`68_FCM-Final-LC-Mask-MTw-Slabs.sh` → `mtw-slabs` |
| [view_candidate_classes.sh](segmentation/candidate_mask/view_candidate_classes.sh) | Compare class labels and memberships within the candidate mask. | `67_Display-FCM-Final-LC-Mask-All9.sh` → `all9`<br>`69_Display-FCM-Final-LC-Mask-MTw-Slabs.sh` → `mtw-slabs` |

## tissue_masks/bounded_qmri

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [fit_bounded_classes.sh](tissue_masks/bounded_qmri/fit_bounded_classes.sh) | Fit four N4 qMRI classes inside a bounded region. | `72_FCM-Bounded-N4-qMRI-K4-fixed.sh`<br>`72_FCM-Bounded-N4-qMRI-K4.sh` |
| [prepare_references.sh](tissue_masks/bounded_qmri/prepare_references.sh) | Prepare reference regions from bounded four-class results. | `73_LC-Tissue-Reference-Masks-Bounded.sh` |
| [clean_reference_edges.sh](tissue_masks/bounded_qmri/clean_reference_edges.sh) | Clean boundary voxels and connected components in the bounded references. | `74_LC-Cleaned-Tissue-Masks.sh` |
| [build_intensity_references.sh](tissue_masks/bounded_qmri/build_intensity_references.sh) | Compare hard and primary reference masks for bounded qMRI. | `75_LC-Intensity-Reference-Masks.sh` |
| [build_ye25_references.sh](tissue_masks/bounded_qmri/build_ye25_references.sh) | Test the Ye 25 percent LC definition against bounded GM. | `77_LC-Intensity-Reference-Masks-GM-Ye25.sh` |
| [clip_ye25_to_box.sh](tissue_masks/bounded_qmri/clip_ye25_to_box.sh) | Limit the Ye25 LC mask to the FCM box for comparison. | `78_LC-Trim-Ye25-to-FCM-Box.sh` |

## tissue_masks/earlier

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [broad_n4_references.sh](tissue_masks/earlier/broad_n4_references.sh) | Recreate the earlier broad N4 reference-mask experiment. | `71_LC-Tissue-Reference-Masks.sh` |
| [raw_local_references.sh](tissue_masks/earlier/raw_local_references.sh) | Compare local masks using the original raw qMRI crop. | `79_LC-Raw-qMRI-Local-Reference-Masks.sh` |

## tissue_masks/raw_qmri

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [prepare_full_ye.sh](tissue_masks/raw_qmri/prepare_full_ye.sh) | Prepare the raw four-class qMRI crop containing the full Ye region. | `80_LC-Raw-qMRI-Local-Reference-Masks-FullYe.sh` |
| [build_ye25_only.sh](tissue_masks/raw_qmri/build_ye25_only.sh) | Build the Ye25-only comparison from the prepared crop. | `81_LC-Raw-qMRI-Final-Ye25-Masks.sh` |
| [intersect_ye25_with_gm.sh](tissue_masks/raw_qmri/intersect_ye25_with_gm.sh) | Define the LC region as the intersection of Ye25 and the original GM class. | `82_LC-Raw-qMRI-Ye25-GM-Intersection.sh` |
| [verify_white_matter.sh](tissue_masks/raw_qmri/verify_white_matter.sh) | Review WM identity and inspect the corrected four-mask set. | `83_LC-Verify-White-Matter.sh` |

## intensities

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [extract_intensities.sh](intensities/extract_intensities.sh) | Measure four tissue masks across individual subjects and the N10 images. | `84_LC-Extract-Tissue-Intensities.sh` |
| [plot_intensities.ipynb](intensities/plot_intensities.ipynb) | Plot the four intensity figures and export their underlying tables. | `85_Plotter.ipynb` |
| [query_intensities.sh](intensities/query_intensities.sh) | Look up tissue values and reproduce the plotted cohort summaries. | `LC3-Query-Intensity-Values.sh` |

## viewers

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [view_final_masks.sh](viewers/view_final_masks.sh) | Overlay the measured LC, GM, WM and CSF masks on MTw echo one. | `LC1-Display-Final-Masks-MTw.sh` |
| [view_images.sh](viewers/view_images.sh) | Select registered subject or group images for FSLeyes. | `LC2-Interactive-Image-Viewer.sh` |
| [present_results.sh](viewers/present_results.sh) | Browse the selected atlas, segmentation and candidate-mask views. | `70_LC-Presentation-FSLeyes-fixed.sh`<br>`70_LC-Presentation-FSLeyes.sh` |

## maintenance

| Script | Purpose | Original name and options |
| --- | --- | --- |
| [organize_image_outputs.py](maintenance/organize_image_outputs.py) | Preview the migration of flat image products into the organized data tree. | `07_Organization.py` |
| [archive_iit_trials.sh](maintenance/archive_iit_trials.sh) | Preview archiving selected Bianciardi registration products. | `36_Archive-Bianciardi-Registrations.sh` |
| [archive_edlow_trials.sh](maintenance/archive_edlow_trials.sh) | Review which Edlow registration experiments can be archived. | `52_Archive-Edlow-Registrations.sh` |
| [review_redundant_outputs.py](maintenance/review_redundant_outputs.py) | List candidate redundant slab, atlas and mask outputs. | `65_Cleanup-Redundant-LC-Atlas-Outputs.py` |

