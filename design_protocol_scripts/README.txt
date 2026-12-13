================================================================================
Computational design of heterochiral protein-peptide binders
================================================================================

SCOPE
-----
These are the scripts used to design heterochiral protein-peptide complexes, i.e.
D-peptide sequences that bind a chosen surface of a protein target. The workflow was
used for the binders described in https://www.nature.com/articles/s41422-024-01014-2;
the pipeline for other D-peptides is largely identical. Target-dependent differences
are confined to (i) the hotspot residues used for grafting, (ii) the residue
selection of the binding pocket, and (iii) threshold values used for filtering.

The workflow has four ingredients:

  * RifDock (rifgen -> RifDock) for rigid-body docking of peptide scaffolds onto a
    mirror-image (D-chirality) copy of the target surface;
  * Rosetta (beta_nov16 / beta_nov16_cart) for interface scoring, sequence design and
    minimization, driven by the XML protocols in this directory;
  * two design rounds: round 1 designs sequence on the docked scaffold, secondary
    structure elements are then extracted from the round-1 designs and re-grafted onto
    scaffolds to produce new backbones for round 2;
  * machine-learning selection between rounds: a per-term likelihood model is fitted on
    a pilot set of designs and used to choose which docks, and later which designs,
    proceed to the next round.

SOFTWARE
--------
  Rosetta 2020.03.61102 bundle        https://www.rosettacommons.org/software/academic
      all rosetta_scripts stages (ROSETTA XML below is written for this release)
  RifDock                             https://github.com/rifdock/rifdock
      rifgen and rifdock
  PatchDock
      initial scaffold docking
  Silent_tools                        https://github.com/bcov77/silent_tools
      reading/writing Rosetta silent files (used by extract_PPI_motifs.py)
  PyRosetta
      invert_chiral.py, mutate_polyXXX.py
  g++
      building motif_clustering/ (a prebuilt 'cluster' binary is included)
  Jupyter, numpy, scipy, pandas, scikit-learn, matplotlib, seaborn
      the notebooks under notebook/

Note that this protocol uses a different Rosetta release from the relaxation step of the
prediction pipeline in the parent directory.

DIRECTORY LAYOUT
-----------------
Create one project directory per target and populate it as follows:

  PROJECT/1.input               target structure, scaffolds, hotspots
  PROJECT/2.rifgen              rifgen settings and output
  PROJECT/3.scoffold_polyVal    scaffolds converted to poly-valine
  PROJECT/4.patchdock           PatchDock output
  PROJECT/5.rifdock             RifDock output
  PROJECT/6.pre_handle          renamed/renumbered RifDock output
  PROJECT/7.predictor_1         round-1 dock scoring
  PROJECT/8.pilot_1             5000-pose pilot designs
  PROJECT/9.fastdesign_1        round-1 FastDesign campaign
  PROJECT/10.motif_graft        motif extraction, clustering and grafting
  PROJECT/11.predictor_2        round-2 dock scoring
  PROJECT/12.pilot_2            round-2 pilot designs
  PROJECT/13.fastdesign_2       round-2 FastDesign campaign
  PROJECT/14.final_filter       final filtering and selection

Files in this directory:
  rifgen.flag rifdock.flag        RifDock / rifgen settings
  predictor.xml predictor2.xml    dock scoring (round 1 / round 2)
  predictor.flags predictor2.flags
  design.xml design2.xml          FastDesign protocols (round 1 / round 2)
  pilot.flags pilot2.flags        5000-pose pilot runs
  fastdesign.flags fastdesign2.flags
  graft.xml grafting.flag         MotifGraft protocol
  filter.xml filter.flags         final filtering
  constraints.comp                residue-composition constraints (round 2)
  invert_chiral.py                make the D-chirality (mirror-image) target
  mutate_polyXXX.py               convert scaffolds to poly-valine
  change_L_name_to_D_name.sh      rename L residues of the peptide chain to D
  renum_chain.pl                  renumber residues per chain
  extract_PPI_motifs.py           extract interface motifs from designs
  get_path_and_hotspot.py         per-residue ddG -> hotspot lists
  convert_cluster_output.py       motif-clustering output -> .dat table
  motif_clustering/               C++ motif clustering (see its own README)
  notebook/predictor.ipynb        round-1 selection model
  notebook/look_at_motifs_by_length_w_hbond.ipynb   motif selection
  notebook/final_filtering.ipynb  final selection

WORKFLOW
--------
Step 1  Initialization
    Create the directory tree above and prepare the list of scaffolds.

Step 2  Target preparation
    Generate the mirror-image target so that the D-peptide can be docked as an
    L-peptide against it (PyRosetta):
        python invert_chiral.py infile.pdb outfile.pdb
        mv outfile.pdb target.pdb
    Reduce the target to a single chain and re-letter it as chain A:
        cat target.pdb | grep '^ATOM' | sed 's/./A/22' > tmp.pdb
        mv tmp.pdb target.pdb

Step 3  Rifgen
    Select the target residues that may host the peptide interface and list them, one
    per line, in rifgen_residues.list. Edit the I/O section of rifgen.flag, then run
    rifgen. Settings as run in this work:
        -rifgen::rif_type RotScoreReq
        -rifgen:apores VAL ILE LEU MET PHE TRP
        -rifgen:donres SER THR TYR GLN ASN HIS HIS_D TRP
        -rifgen:accres SER THR TYR GLU GLN ASP ASN HIS HIS_D
        -rifgen:score_threshold -0.5      (kcal/mol, minimum score per rotamer)
        -rifgen:hbond_weight 2.0
        -min_hb_quality_for_satisfaction -0.25
        -rifgen:extra_rotamers false  -rifgen:extra_rif_rotamers true
    16 CPU / 100 GB RAM, about 8 h per target. Keep the log: the block at its end is
    needed for rifdock. Convert the output target to chain B.

Step 4  Scoffold_polyVal
    Convert the scaffolds to poly-valine, e.g. with mutate_polyXXX.py.

Step 5  Patchdock
    Dock the poly-valine scaffolds to the target:
        patch_dock.Linux ${scaf}.params ${scaf}.out

Step 6  Rifdock
    Copy the docking block from the end of rifgen.log to the top of rifdock.flag and
    run rifdock. Settings as run in this work:
        -rif_dock:n_pdb_out 30              max output poses per scaffold
        -rif_dock:redundancy_filter_mag 1.0 RMSD clustering of output
        -rif_dock:patchdock_top_ranks 2000  keep top N PatchDock inputs
        -beam_size_M 5  -hsearch_scale_factor 1.2
        -rif_dock:global_score_cut -8.0     discard poses worse than this
        -hbond_weight 2.0  -scaff_bb_hbond_weight 2.0
        -output_full_scaffold

Step 7  Pre_handle
    Rename the peptide chain from L to D residue names and renumber each chain:
        change_L_name_to_D_name.sh     (sed-based renaming of chain B)
        renum_chain.pl                 (residue renumbering per chain)
    change_L_name_to_D_name.sh maps ALA->DAL, CYS->DCY, ASP->DAS, GLU->DGU, PRO->DPR,
    LYS->DLY, THR->DTH, SER->DSE, ASN->DAN, GLN->DGN, HIS->DHI, TRP->DTR, TYR->DTY,
    ILE->DIL, LEU->DLE, PHE->DPH, MET->DME, ARG->DAR, VAL->DVA. Adjust the chain
    letter in the script if the peptide is not chain B.

Step 8  Predictor_1
    RifDock finds good docks but scores them poorly, so every dock is first re-scored
    and the bad ones discarded. predictor.xml runs, in sequence, a hard-target/soft
    -repulsive packing and two minimization cycles:
        hard_pack -> softish_min -> hard_min
    then reports (thresholds as configured):
        ddg_norepack          <= 0        (beta_nov16, no repacking)
        interface_buried_sasa
        interface_sc          >= 0.55     (shape complementarity)
        score_per_res         <= -3.5     (binder chain alone, per residue)
        contact_molecular_surface, contact_patch
    Run with predictor.flags (-out:file:score_only score.sc) over the RifDock silent
    file. The result is predictor_runs.sc.

Step 9  Pilot_1
    5000 randomly selected docks are carried through the full design protocol
    (design.xml + pilot.flags) to provide labelled training data for step 10. The
    result is pilot_runs.sc.

Step 10  Fastdesign_1
    notebook/predictor.ipynb merges pilot_runs.sc with predictor_runs.sc, applies the
    score cuts below and fits a per-term likelihood model on the pilot outcomes; the
    model then scores every dock. The notebook offers two equivalent ways to choose the
    set to design: an absolute number (number_to_design, 100000 as shipped) or a score
    threshold (log10 predicted success >= -2.7, i.e. about 2e-3 predicted success
    probability). Either way the selected tags are written to
    predicted_fastdesign_tags_100000.list.
    Cuts used (predictor-side score names in predictor_runs.sc):
        interface_buried_sasa        >= 1400
        ddg (ddg_norepack)           <= -35
        score_per_res                <= -2.7
        interface_sc                 >= 0.65
        contact_molecular_surface    >= 450
        contact_patch                >= 300
    FastDesign then runs on the selected models (design.xml + fastdesign.flags).

Step 11  Motif_graft
    (a) Extract interface motifs from the FastDesign models:
            extract_PPI_motifs.py -ref_pdb ... -ddg_threshold -15 ...
        -ddg_threshold is the motif-level ddG cutoff; -motif_size_helix /
        -motif_size_strand cap the length of the extracted elements.
    (b) Cluster the motifs (TM-score-like structural clustering at 0.5):
            motif_clustering/cluster all_cluster.list 0.5 a
            python convert_cluster_output.py cluster_results.list > cluster_results.dat
    (c) notebook/look_at_motifs_by_length_w_hbond.ipynb groups motifs by length and
        secondary-structure type (H helix, E strand) and keeps, per group, the best
        motifs by best_hbond_to_crit, by best_ddg and by the combined
        super_ddg = -2*best_hbond_to_crit + best_ddg; the lists are written to
        motifs_by_size_H/ and motifs_by_size_E/.
    (d) Derive hotspots from the per-residue ddG relative to alanine:
            python get_path_and_hotspot.py <(cat motifs_by_size/*.list) \
                > motifs_to_use_w_hotspots.list
        A residue is a hotspot when per_res_ddg - per_res_ddg_ala < -2.0.
    (e) Graft the motifs onto the scaffolds (graft.xml + grafting.flag). MotifGraft
        settings as run:
            RMSD_tolerance 0.5, NC_points_RMSD_tolerance 1.0
            full_motif_bb_alignment 1, allow_independent_alignment_per_fragment 0
            graft_only_hotspots_by_replacement 1
            revert_graft_to_native_sequence 1, allow_repeat_same_graft_output 0
            clash_score_cutoff 10 (clash_test_residue ALA)
            output_cluster_tolerance 2.0
        The protocol re-letters the binder to chain A, packs the interface excluding the
        hotspots, minimizes, and then applies interface_buried_sasa_minned_cut (interface
        SASA >= %%initial_sasa_threshold%%), fa_atr_pocket_minned (<= -15) and
        hydrophobic_residue_contacts_minned, and reports the score of the retained sheet
        segment (has_sheet). A cart_bonded <= 200 filter (score_cart) is defined but its
        <Add ...> line is inert, so it does not act as a cut in the shipped file.

Step 12  Predictor_2
    The same scoring as step 8, with predictor2.xml / predictor2.flags. The grafting
    output is not renumbered, so the pocket residue list is read with reverse="true";
    that single line is the only difference between predictor.xml and predictor2.xml.

Step 13  Pilot_2
    5000 randomly selected grafted models through the round-2 design protocol
    (design2.xml + pilot2.flags).

Step 14  Fastdesign_2
    As step 10 (notebook/predictor.ipynb), applied to the round-2 scores; the top
    designs are carried through FastDesign with design2.xml + fastdesign2.flags.

Step 15  Final_filter
    filter.xml scores every round-2 design, then notebook/final_filtering.ipynb applies
    the final cuts and a fragment-quality check (h5_database.h5), writing the list of
    designs to order. Cuts as configured:
        interface_buried_sasa        >= 1400
        ddg                          <= -28
        interface_sc                 >= 0.6
        score_per_res                <= -2.6
        interface_sc_median_dist     <= 0.7
        contact_molecular_surface    >= 450
        contact_MS                   >= 350
        contact_patch                >= 300
        vbuns                        <= 2
        sbuns                        <= 2
    filter.xml also reports the hydrophobic/polar interface SASA, contact molecular
    surface at three window sizes (near_squared_size 3/5/7) and the exposed hydrophobic
    area of the target (np_target_exposed_approx = np - sasa/2, threshold 1).

CAMPAIGN SIZES (as run)
-----------------------
  5000 docks          pilot designs for the round-1 selection model
  ~10000 docks        carried into FastDesign round 1
  ~100000 designs     round-2 FastDesign input
  ~10000 designs      survivors of the final filter, taken to experiment

PARAMETER REFERENCE
-------------------
Score functions (design.xml):
  sfxn           beta_nov16          interface scoring, score_per_res, minimum
  sfxn_relax     beta_nov16 + arg_cation_pi 3, approximate_buried_unsat_penalty 5
                 (burial_atomic_depth 3.5, hbond_energy_threshold -0.5)
  sfxn_design    beta_nov16 + res_type_constraint 1.5, aa_composition 1.0,
                 arg_cation_pi 3, approximate_buried_unsat_penalty 5
                 (cross-chain hbond bonus -1)
  sfxn_dslf      beta_nov16 with disulfide handling, used by the ddg filter
  vdw_sol        fa_atr 1.0, fa_rep 0.55, fa_sol 1.0 (hydrophobic ddG)
  sfxn_fa_atr    fa_atr only (pocket ddG)

FastDesign (design.xml):
  scorefxn sfxn_design, repeats 1, relaxscript InterfaceDesign2019, non-cartesian,
  min_type dfpmin_armijo_nonmonotone;
  movable: binder chain 1, backbone + side chains; target chain 2, side chains only;
  jump 1 movable. Two FastDesign passes are run, followed by clear_constraints and a
  FastRelax in sfxn_relax.
  Design restrictions: sequence design only at the interface (restrict_to_interface),
  target and hotspots allowed to repack only, GLY/LYS/PRO disallowed in round 1 (LYS
  allowed in round 2), PRO/GLY restricted, layer_design_F_boundary_M, interface
  upweighted 3x, ex1/ex2aro extra rotamers, rotamer probabilities 0.8
  (dunbrack_prob_* 0.8).
  Composition constraints (aa_composition, weight 1.0): TRP capped at 3 and MET at 2
  (constant up to the cap, linear penalty beyond it) and >=30% polar residues
  (D,E,H,K,N,Q,R,S,T,Y) within the hydrophobic subset (quadratic ramp below 0.30). One
  further composition penalty is loaded from constraints.comp.

Round-1 filters that are evaluated together with the design (design2.xml is identical
unless noted):
  ddg                  <= -10, 5 repeats with repacking (sfxn_dslf)
  interface_sc         >= 0.55
  score_per_res        <= -3.5 (binder alone, before and after relaxation)
  vbuns/sbuns          BuriedUnsatHbonds, ddG-style, probe 1.1 A, atomic depth 5.0 A,
                       max_hbond_energy 1.5 (round 2 omits dalphaball_sasa)
  interface_buried_sasa, hydrophobic_residue_contacts, contact_molecular_surface,
  contact_patch (patchdock_res vs binder), fa_atr_pocket <= -15,
  ddg_hydrophobic <= -10 (vdw_sol, polar residues deleted)

NOTES AND KNOWN ISSUES
----------------------
  * Placeholders: %%targetpdb%%, %%motifpdb%%, %%hotspots%%, %%patchdock_res%%,
    %%initial_sasa_threshold%%, %%SASA_THRESHOLD%% are substituted at run time, either
    by -script_vars (see the .flags files) or by editing the XML. The pocket residue
    lists in the flags (patchdock_res=...) are target-specific and must be replaced.
  * Several lines in the XML files are inert: an entry only takes effect if it is a
    real tag (leading '<'). Lines such as 'Add filter_name="..." />' or
    'SSPrediction name="..."' without '<' are text and are ignored by Rosetta. The
    consequence is that the SSPrediction-based filters (pre_sspred_overall,
    pre_mismatch_probability) are defined but never applied in the shipped files; they
    would additionally require PSIPRED (runpsipred / runpsipred_single) on PATH.
  * design.xml refers to constraint.comp (singular) while the file provided here is
    constraints.comp; design2.xml uses the correct name. Edit design.xml if the
    composition constraint mover aborts.
  * Some .flags files contain absolute paths (for example the DAlphaBall executable and
    -indexed_structure_store:fragment_store h5_database.h5). These must point at your
    own Rosetta installation and fragment library.
  * Flag file names differ by one character in places ('grafting.flag' is the file,
    'graft.flags' is what the step text calls it); use the file names as shipped.
  * Campaign sizes are not stored in the flag files: -nstruct is given on the command
    line (see CAMPAIGN SIZES).
