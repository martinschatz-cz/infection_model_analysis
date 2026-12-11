/*
 * Phase2_Report.ijm  --  PHASE 2, STEP 2: background correction, derived
 *                        quantities, group comparison
 * =====================================================================
 *
 * Companion document: Phase2_Report.md
 * Design document:    idea.md  (section 4 "Step 5", section 7 statistics)
 *
 * WHAT THIS DOES
 *   Reads the CSV tables written by Phase2_Measure.ijm and produces the
 *   numbers you actually compare. It never touches a pixel, so you can re-run
 *   it as often as you like - after excluding an image, after adding
 *   samples.csv, after changing the background model - without re-measuring
 *   anything.
 *
 *   1. Background is subtracted ARITHMETICALLY, per image, from the background
 *      ROIs measured inside that same image. Negatives are kept. Clamping at
 *      zero would add a positive bias, and that bias would be largest exactly
 *      where the signal is weakest - i.e. in the most diluted group, which is
 *      the comparison you care about.
 *   2. Derived per-field quantities: net GFP per nucleus, per unit area, the
 *      extracellular (unattached) fraction, and the associated fraction.
 *      Both of the last two matter: an effect that appears only in the
 *      extracellular fraction is a settling / adhesion artefact, not more
 *      infection.
 *   3. Group summary with mean / median / SD / SEM / 95 % CI / CV.
 *   4. Pairwise Welch t-tests in log space, reported as a fold-change with a
 *      95 % CI. Log space because brightness differences are multiplicative
 *      and the distributions are right-skewed; Welch because the groups may
 *      not have equal variance.
 *   5. A replicate check: how much do fields within one replicate agree, and
 *      how much do replicates within one group disagree. If the second is not
 *      larger, "n" was never the number of fields.
 *
 * WHAT IT DELIBERATELY DOES NOT DO
 *   - It does not compare green with red. Different laser powers make that
 *     meaningless; the two channels are summarised separately.
 *   - It does not declare a nucleus dead. That is Phase 1, a single fixed PI
 *     threshold decided once for the whole experiment.
 *   - It does not silently drop images. Anything it excludes is listed, with a
 *     reason, in the log and in a qc_reason column.
 *
 * USAGE
 *   Run Phase2_Measure.ijm first. Then point inDir at the SAME output folder.
 */

#@ File (label = "Input folder (Phase2_Measure output)", style = "directory") inDir
#@ File (label = "Output folder", style = "directory") outDir
#@ Number (label = "Pixel size (um/px)", value = 0.6198) pixelSize
#@ Number (label = "ADC ceiling (ADU)", value = 4095) satCeiling
#@ Number (label = "Working ceiling (ADU)", value = 3200) workCeiling
#@ Number (label = "k for limit of detection", value = 3) kLoD
#@ Number (label = "Min nuclei per field to keep", value = 10) minNuclei
#@ Boolean (label = "Exclude fields failing QC", value = true) excludeBadQc

MEASURE_LOG  = "phase2_measure_log.txt";
GLOBAL_CSV   = "phase2_global.csv";
QC_CSV       = "phase2_qc.csv";
NUC_CSV      = "phase2_per_nucleus.csv";
FIELD_CSV    = "phase2_per_field.csv";

FIELD_REPORT  = "phase2_field_report.csv";
GROUP_REPORT  = "phase2_group_report.csv";
PAIRWISE_CSV  = "phase2_pairwise.csv";
REPLICATE_CSV = "phase2_replicate_check.csv";
LOG_TXT       = "phase2_report_log.txt";

outField = outDir + File.separator + FIELD_REPORT;
outGroup = outDir + File.separator + GROUP_REPORT;
outPair  = outDir + File.separator + PAIRWISE_CSV;
outRep   = outDir + File.separator + REPLICATE_CSV;
logPath  = outDir + File.separator + LOG_TXT;

// File.* dispatches on a fixed name list in ij/macro/Functions.java: there is
// no File.deleteFile. File.delete returns "1"/"0" and is harmless when the file
// is absent; the result is assigned to a throwaway variable because a bare call
// would print it to the Log window. File.append adds its own newline, so the
// append calls below pass rows WITHOUT a trailing newline.

// File.append creates the file but not the folder, and it raises a macro error
// if the folder is missing. Fail here with a readable message instead of on
// the first header write.
if (!File.isDirectory(outDir)) {
	print("Output directory does not exist: " + outDir);
	print("Point the dialog at the folder Phase2_Measure.ijm wrote to.");
	exit();
}

delOk = File.delete(outField);
delOk = File.delete(outGroup);
delOk = File.delete(outPair);
delOk = File.delete(outRep);
delOk = File.delete(logPath);

PIX2 = pixelSize * pixelSize;

// ---------------------------------------------------------------------------
// 1.  Load the field table
// ---------------------------------------------------------------------------
//   Column indices must match FIELD_HEADER in Phase2_Measure.ijm.

loadLines(inDir + File.separator + FIELD_CSV);
if (LINES.length == 0) {
	say("Nothing to read - " + FIELD_CSV + " is missing or empty in " + inDir);
	say("Run Phase2_Measure.ijm first.");
	exit();
}
NF = LINES.length;
F_IMG = newArray(NF); F_GRP = newArray(NF); F_CON = newArray(NF); F_REP = newArray(NF);
F_FLD = newArray(NF); F_NNUC = newArray(NF); F_FOVUM2 = newArray(NF);
F_GMEAN = newArray(NF); F_GMED = newArray(NF); F_GSD = newArray(NF);
F_GMAX = newArray(NF); F_GINT = newArray(NF);
F_PMEAN = newArray(NF); F_PMED = newArray(NF); F_PSD = newArray(NF);
F_PMAX = newArray(NF); F_PINT = newArray(NF);
F_NUCFRAC = newArray(NF); F_BGGM = newArray(NF); F_BGGS = newArray(NF);
F_BGPM = newArray(NF); F_BGPS = newArray(NF); F_NBGR = newArray(NF);
F_LOD = newArray(NF); F_GAF = newArray(NF);

for (i = 0; i < NF; i++) {
	f = split(LINES[i], ",");
	if (f.length < 25) { say("skipping malformed field row " + i); continue; }
	F_IMG[i]=f[0]; F_GRP[i]=f[1]; F_CON[i]=f[2]; F_REP[i]=f[3]; F_FLD[i]=f[4];
	F_NNUC[i]=num(f[5]); F_FOVUM2[i]=num(f[6]);
	F_GMEAN[i]=num(f[7]); F_GMED[i]=num(f[8]); F_GSD[i]=num(f[9]);
	F_GMAX[i]=num(f[10]); F_GINT[i]=num(f[11]);
	F_PMEAN[i]=num(f[12]); F_PMED[i]=num(f[13]); F_PSD[i]=num(f[14]);
	F_PMAX[i]=num(f[15]); F_PINT[i]=num(f[16]);
	F_NUCFRAC[i]=num(f[17]);
	F_BGGM[i]=num(f[18]); F_BGGS[i]=num(f[19]); F_BGPM[i]=num(f[20]); F_BGPS[i]=num(f[21]);
	F_NBGR[i]=num(f[22]); F_LOD[i]=num(f[23]); F_GAF[i]=num(f[24]);
}

// pooled global GFP threshold, for the log summary
globalLod = NaN; pooledBgMean = NaN; pooledBgSd = NaN;
gpath = inDir + File.separator + GLOBAL_CSV;
if (File.exists(gpath)) {
	gl = split(File.openAsString(gpath), "\n");
	for (i = 1; i < gl.length; i++) {
		kv = split(sTrim(gl[i]), ",");
		if (kv.length < 2) continue;
		if (kv[0] == "gfp_lod") globalLod = num(kv[1]);
		if (kv[0] == "pooled_bg_gfp_mean") pooledBgMean = num(kv[1]);
		if (kv[0] == "pooled_bg_gfp_sd") pooledBgSd = num(kv[1]);
	}
}

// worst "fraction above working ceiling" per image, from the QC table
loadLines(inDir + File.separator + QC_CSV);
QC_IMG = newArray(0); QC_WORK = newArray(0);
for (i = 0; i < LINES.length; i++) {
	f = split(LINES[i], ",");
	if (f.length < 6) continue;
	if (f[1] != "gfp" && f[1] != "pi") continue;
	QC_IMG = Array.concat(QC_IMG, f[0]);
	QC_WORK = Array.concat(QC_WORK, num(f[5]));
}

// ---------------------------------------------------------------------------
// 2.  QC gate
// ---------------------------------------------------------------------------

KEEP = newArray(NF); REASON = newArray(NF); nKeep = 0;
for (i = 0; i < NF; i++) {
	KEEP[i] = true; REASON[i] = "";
	if (isNaN(F_NNUC[i]) || F_NNUC[i] < minNuclei) addReason(i, "nuclei<" + minNuclei);
	if (isNaN(F_NBGR[i]) || F_NBGR[i] < 1)        addReason(i, "no_background_ROIs");
	if (isNaN(F_BGGM[i]) || isNaN(F_BGPM[i]))     addReason(i, "background_NaN");
	if (F_GMAX[i] >= satCeiling)                  addReason(i, "gfp_saturated");
	if (F_PMAX[i] >= satCeiling)                  addReason(i, "pi_saturated");
	w = worstWork(F_IMG[i]);
	if (!isNaN(w) && w > 0.05)                    addReason(i, "above_working_ceiling");
	if (excludeBadQc && REASON[i] != "") KEEP[i] = false;
	if (KEEP[i]) nKeep++;
}
say("Fields: " + NF + " measured, " + nKeep + " kept"
	+ (excludeBadQc ? "" : " (QC exclusion disabled - all kept)"));
for (i = 0; i < NF; i++) if (REASON[i] != "") say("  QC " + F_IMG[i] + ": " + REASON[i]);

// ---------------------------------------------------------------------------
// 3.  Per-nucleus aggregation (net of background)
// ---------------------------------------------------------------------------
//   The nucleus table is written in the same order as the field table, so a
//   single forward pass with a moving pointer is enough to attribute rows.

loadLines(inDir + File.separator + NUC_CSV);
NN = LINES.length;
// newArray(n) fills with NaN, and NaN + x is NaN, so every accumulator has to
// be zeroed explicitly before it is used with += or ++.
sumGInt = newArray(NF); sumPInt = newArray(NF);
cntPi = newArray(NF); cntAll = newArray(NF);
gfpList = newArray(NF); piList = newArray(NF);
for (i = 0; i < NF; i++) {
	sumGInt[i] = 0; sumPInt[i] = 0; cntPi[i] = 0; cntAll[i] = 0;
	gfpList[i] = ""; piList[i] = "";
}

fi = 0; curImg = "";
for (r = 0; r < NN; r++) {
	f = split(LINES[r], ",");
	if (f.length < 20) continue;
	img = f[0];
	while (fi < NF - 1 && F_IMG[fi] != img) fi++;
	if (F_IMG[fi] != img) continue;
	aPx   = num(f[7]);          // nuc_area_px - background is per PIXEL, not per um2
	gMean = num(f[8]);  gMed = num(f[9]);  gInt = num(f[10]);
	pMean = num(f[12]); pMed = num(f[13]); pInt = num(f[14]);
	bG = F_BGGM[fi]; bP = F_BGPM[fi];
	if (isNaN(aPx) || isNaN(gInt) || isNaN(bG)) continue;

	gNet = gInt - bG * aPx;                       // never clamped at zero
	pNet = (isNaN(pInt) || isNaN(bP)) ? NaN : pInt - bP * aPx;
	sumGInt[fi] += gNet;
	if (!isNaN(pNet)) sumPInt[fi] += pNet;
	cntAll[fi]++;

	gfpList[fi] = gfpList[fi] + (gfpList[fi]=="" ? "" : ";") + fmt(gMed - bG);
	if (!isNaN(pMed)) piList[fi] = piList[fi] + (piList[fi]=="" ? "" : ";") + fmt(pMed - bP);

	lodHere = bG + kLoD * (isNaN(F_BGPS[fi]) ? 0 : F_BGPS[fi]);
	if (!isNaN(pMed) && pMed > lodHere) cntPi[fi]++;
}

// ---------------------------------------------------------------------------
// 4.  Derived per-field quantities + field report
// ---------------------------------------------------------------------------

D_GMED_NET  = newArray(NF);   // median net GFP per nucleus  (primary readout)
D_GMEAN_NET = newArray(NF);   // mean net GFP per nucleus
D_GINT_N    = newArray(NF);   // net GFP integrated density per nucleus
D_GINT_UM2  = newArray(NF);   // net GFP per um2 of field
D_EXC_UM2   = newArray(NF);   // extracellular net GFP per um2
D_ASSOC     = newArray(NF);   // associated fraction
D_PMED_NET  = newArray(NF);
D_PINT_N    = newArray(NF);
D_PFRAC_LOD = newArray(NF);
D_NUC_PER_F = newArray(NF);
D_FOVNET    = newArray(NF);   // whole-field net GFP (total association)
D_FOVNET_UM2= newArray(NF);

File.append(
	"image,group,condition,replicate,field,qc_pass,qc_reason,n_nuclei,fov_area_um2,"
	+ "bg_gfp_mean,bg_gfp_sd,bg_pi_mean,bg_pi_sd,gfp_lod_field,gfp_areafraction_global,"
	+ "gfp_mean_net,gfp_median_net,gfp_intden_net,gfp_intden_net_per_nucleus,gfp_intden_net_per_um2,"
	+ "pi_mean_net,pi_median_net,pi_intden_net,pi_intden_net_per_nucleus,pi_frac_above_lod,"
	+ "fov_gfp_intden_net,fov_gfp_intden_net_per_um2,extracellular_gfp_net,extracellular_gfp_net_per_um2,"
	+ "associated_fraction,nuclei_area_fraction,gfp_median_net_per_nucleus",
	outField);

for (i = 0; i < NF; i++) {
	gLodField = (isNaN(F_BGGM[i]) || isNaN(F_BGGS[i])) ? NaN : F_BGGM[i] + kLoD * F_BGGS[i];
	gMeanNet = F_GMEAN[i] - F_BGGM[i];
	gMedNet  = F_GMED[i]  - F_BGGM[i];
	gFovNet  = F_GINT[i]  - F_BGGM[i] * (F_FOVUM2[i] / PIX2);
	gNucNet  = sumGInt[i];
	exc      = gFovNet - gNucNet;
	assoc    = (gFovNet > 0) ? gNucNet / gFovNet : NaN;

	D_GMED_NET[i]  = medOf(gfpList[i]);
	D_GMEAN_NET[i] = gMeanNet;
	D_GINT_N[i]    = (cntAll[i] > 0) ? gNucNet / cntAll[i] : NaN;
	D_GINT_UM2[i]  = gFovNet / F_FOVUM2[i];
	D_EXC_UM2[i]   = exc / F_FOVUM2[i];
	D_ASSOC[i]     = assoc;
	D_PMED_NET[i]  = medOf(piList[i]);
	D_PINT_N[i]    = (cntAll[i] > 0) ? sumPInt[i] / cntAll[i] : NaN;
	D_PFRAC_LOD[i] = (cntAll[i] > 0) ? cntPi[i] / cntAll[i] : NaN;
	D_NUC_PER_F[i] = F_NNUC[i];
	D_FOVNET[i]    = gFovNet;
	D_FOVNET_UM2[i]= gFovNet / F_FOVUM2[i];

	File.append(csvLine(newArray(
		F_IMG[i], F_GRP[i], F_CON[i], F_REP[i], F_FLD[i],
		KEEP[i] ? "yes" : "no", REASON[i],
		F_NNUC[i], fmt(F_FOVUM2[i]),
		fmt(F_BGGM[i]), fmt(F_BGGS[i]), fmt(F_BGPM[i]), fmt(F_BGPS[i]),
		fmt(gLodField), fmt(F_GAF[i]),
		fmt(gMeanNet), fmt(gMedNet), fmt(gNucNet), fmt(D_GINT_N[i]), fmt(D_GINT_UM2[i]),
		fmt(F_PMEAN[i]-F_BGPM[i]), fmt(F_PMED[i]-F_BGPM[i]), fmt(sumPInt[i]), fmt(D_PINT_N[i]), fmt(D_PFRAC_LOD[i]),
		fmt(gFovNet), fmt(D_FOVNET_UM2[i]), fmt(exc), fmt(D_EXC_UM2[i]),
		fmt(assoc), fmt(F_NUCFRAC[i]), fmt(D_GMED_NET[i])
	)), outField);
}

// ---------------------------------------------------------------------------
// 5.  Groups
// ---------------------------------------------------------------------------

GRP = newArray(0);
for (i = 0; i < NF; i++) if (KEEP[i]) GRP = addUnique(GRP, F_GRP[i]);
Array.sort(GRP);
nG = GRP.length;
if (nG == 0) { say("No fields passed QC."); exit(); }

MET = newArray(
	"gfp_median_net_per_nucleus",
	"gfp_mean_net_per_nucleus",
	"gfp_intden_net_per_nucleus",
	"gfp_intden_net_per_um2",
	"fov_gfp_intden_net",
	"fov_gfp_intden_net_per_um2",
	"extracellular_gfp_net_per_um2",
	"associated_fraction",
	"pi_median_net_per_nucleus",
	"pi_intden_net_per_nucleus",
	"pi_frac_above_lod",
	"nuclei_per_field",
	"nuclei_area_fraction",
	"gfp_areafraction_global"
);
NM = MET.length;

File.append("metric,group,n,mean,median,sd,sem,ci95_low,ci95_high,cv", outGroup);
for (g = 0; g < nG; g++) {
	for (m = 0; m < NM; m++) {
		v = collect(GRP[g], m);
		statsOf(v);
		File.append(csvLine(newArray(
			MET[m], GRP[g], stN, fmt(stMean), fmt(stMedian), fmt(stSd), fmt(stSem),
			fmt(stLo), fmt(stHi), fmt(stCv)
		)), outGroup);
	}
}

// ---------------------------------------------------------------------------
// 6.  Pairwise comparisons, Welch t-test in log10 space
// ---------------------------------------------------------------------------

File.append(
	"metric,group_a,group_b,n_a,n_b,geomean_a,geomean_b,ratio_a_over_b,"
	+ "ci95_low,ci95_high,t,df,p,note", outPair);

for (m = 0; m < NM; m++) {
	for (a = 0; a < nG; a++) {
		for (b = a + 1; b < nG; b++) {
			va = collect(GRP[a], m);
			vb = collect(GRP[b], m);
			welch(va, vb);
			note = wNote;
			if (wOk) {
				File.append(csvLine(newArray(
					MET[m], GRP[a], GRP[b], wN1, wN2,
					fmt(pow(10, wM1)), fmt(pow(10, wM2)), fmt(pow(10, wDiff)),
					fmt(pow(10, wDiff - wTc*wSe)), fmt(pow(10, wDiff + wTc*wSe)),
					fmt(wT), d2(wDf), fmtP(wP), note
				)), outPair);
			} else {
				File.append(csvLine(newArray(
					MET[m], GRP[a], GRP[b], "na","na","na","na","na","na","na","na","na","na", note
				)), outPair);
			}
		}
	}
}

// ---------------------------------------------------------------------------
// 7.  Replicate check: within-replicate vs within-group spread
// ---------------------------------------------------------------------------
//   If fields within one replicate differ as much as replicates within one
//   group, then the field is the experimental unit and the "n" you thought you
//   had was never real. Report both spreads; do not guess.

File.append("group,replicate,n_fields,gfp_intden_net_per_nucleus_mean,gfp_intden_net_per_nucleus_sd", outRep);
REP = newArray(0);
// F_GRP is indexed by field; GRP is the unique-group array (length nG) and is NOT
// a valid index here - reading GRP[i] with i up to NF-1 would go out of range.
for (i = 0; i < NF; i++) if (KEEP[i]) REP = addUnique(REP, F_GRP[i] + "|" + F_REP[i]);
Array.sort(REP);
for (k = 0; k < REP.length; k++) {
	p = split(REP[k], "|");
	v = newArray(0);
	for (i = 0; i < NF; i++) {
		if (KEEP[i] && F_GRP[i] == p[0] && F_REP[i] == p[1]) v = Array.concat(v, D_GINT_N[i]);
	}
	statsOf(v);
	File.append(csvLine(newArray(p[0], p[1], stN, fmt(stMean), fmt(stSd))), outRep);
}
for (g = 0; g < nG; g++) {
	v = newArray(0);
	for (i = 0; i < NF; i++) if (KEEP[i] && F_GRP[i] == GRP[g]) v = Array.concat(v, D_GINT_N[i]);
	statsOf(v);
	File.append(csvLine(newArray(GRP[g], "(all replicates pooled)", stN, fmt(stMean), fmt(stSd))), outRep);
}

// ---------------------------------------------------------------------------
// 8.  Is the PI channel compressed?
// ---------------------------------------------------------------------------
//   Phase 2 re-opens the red channel as a brightness measurement. It is only
//   worth reporting if the dead-nuclei signal is not squashed against the top
//   of the detector.

worstPiMax = 0; nPiNear = 0;
for (i = 0; i < NF; i++) {
	if (!KEEP[i]) continue;
	if (F_PMAX[i] > worstPiMax) worstPiMax = F_PMAX[i];
	if (F_PMAX[i] > workCeiling) nPiNear++;
}
if (nPiNear > 0) {
	say("PI WARNING: " + nPiNear + " kept field(s) exceed the working ceiling " + workCeiling
		+ " (worst max " + fmt(worstPiMax) + "). Red brightness may be compressed -"
		+ " treat PI medians as a lower bound, not a measurement.");
} else {
	say("PI channel: worst max " + fmt(worstPiMax) + " ADU, below the working ceiling " + workCeiling + ".");
}

// ---------------------------------------------------------------------------
// 9.  Headline numbers
// ---------------------------------------------------------------------------

say("");
say("=== headline: net GFP per nucleus (primary readout) ===");
for (g = 0; g < nG; g++) {
	v = collect(GRP[g], 0);
	statsOf(v);
	say("  " + GRP[g] + ": median " + fmt(stMedian) + " ADU  (mean " + fmt(stMean)
		+ ", sd " + fmt(stSd) + ", 95% CI " + fmt(stLo) + ".." + fmt(stHi) + ", n=" + stN + " fields)");
}
say("");
say("=== headline: net GFP integrated density per field ===");
for (g = 0; g < nG; g++) {
	v = collect(GRP[g], 4);
	statsOf(v);
	say("  " + GRP[g] + ": median " + fmt(stMedian) + " ADU  (n=" + stN + ")");
}
say("");
say("Pooled background GFP " + fmt(pooledBgMean) + " +/- " + fmt(pooledBgSd)
	+ " ADU, global limit of detection " + fmt(globalLod) + " ADU.");
say("Green and red were NOT compared with each other - different laser powers.");
say("Outputs: " + FIELD_REPORT + ", " + GROUP_REPORT + ", " + PAIRWISE_CSV + ", " + REPLICATE_CSV);

// ===========================================================================
//  Helpers
// ===========================================================================

function collect(groupName, m) {
	var i, v;
	v = newArray(0);
	for (i = 0; i < NF; i++) {
		if (!KEEP[i] || F_GRP[i] != groupName) continue;
		v = Array.concat(v, metricValue(m, i));
	}
	return v;
}

function metricValue(m, i) {
	if (m == 0)  return D_GMED_NET[i];
	if (m == 1)  return D_GMEAN_NET[i];
	if (m == 2)  return D_GINT_N[i];
	if (m == 3)  return D_GINT_UM2[i];
	if (m == 4)  return D_FOVNET[i];
	if (m == 5)  return D_FOVNET_UM2[i];
	if (m == 6)  return D_EXC_UM2[i];
	if (m == 7)  return D_ASSOC[i];
	if (m == 8)  return D_PMED_NET[i];
	if (m == 9)  return D_PINT_N[i];
	if (m == 10) return D_PFRAC_LOD[i];
	if (m == 11) return D_NUC_PER_F[i];
	if (m == 12) return F_NUCFRAC[i];
	return F_GAF[i];
}

function statsOf(v) {
	var i, k, a, tc, s;
	stN = 0; stMean = NaN; stMedian = NaN; stSd = NaN;
	stSem = NaN; stLo = NaN; stHi = NaN; stCv = NaN;
	k = 0;
	for (i = 0; i < v.length; i++) if (!isNaN(v[i])) k++;
	if (k == 0) return;
	a = newArray(k);
	k = 0;
	for (i = 0; i < v.length; i++) if (!isNaN(v[i])) { a[k] = v[i]; k++; }
	stN = k;
	Array.sort(a);
	s = 0; for (i = 0; i < k; i++) s += a[i];
	stMean = s / k;
	stMedian = (k % 2 == 1) ? a[(k-1)/2] : 0.5 * (a[k/2 - 1] + a[k/2]);
	if (k > 1) {
		s = 0; for (i = 0; i < k; i++) s += (a[i]-stMean)*(a[i]-stMean);
		stSd = sqrt(s / (k - 1));
		stSem = stSd / sqrt(k);
		tc = tCrit(k - 1);
		stLo = stMean - tc * stSem;
		stHi = stMean + tc * stSem;
		stCv = (stMean != 0) ? stSd / stMean : NaN;
	}
}

/*
   Welch's t-test on log10 of the values.
   Log space because brightness differences are multiplicative and the
   distributions are right-skewed; Welch because equal variance between a
   sparse and a dense group is exactly the assumption you should not make.
   Results are back-transformed, so the reported quantity is a fold-change
   with a 95 % CI - which is what should be plotted and quoted.
   Values <= 0 have no logarithm and are dropped; if that leaves too few on
   either side, wOk is false and the reason is written into the CSV instead of
   a fake p-value.
*/
function welch(v1, v2) {
	var i, a, b, s;
	wOk = false; wNote = "";
	wN1 = 0; wN2 = 0; wM1 = NaN; wM2 = NaN; wS1 = NaN; wS2 = NaN;
	wT = NaN; wDf = NaN; wP = NaN; wDiff = NaN; wSe = NaN; wTc = NaN;

	a = logs(v1); b = logs(v2);
	wN1 = a.length; wN2 = b.length;
	if (wN1 < 2 || wN2 < 2) {
		wNote = "too few positive values (n_a=" + wN1 + ", n_b=" + wN2 + ")";
		return;
	}
	wM1 = meanOf(a); wM2 = meanOf(b);
	wS1 = sdOf(a);   wS2 = sdOf(b);
	if (isNaN(wS1) || isNaN(wS2)) { wNote = "undefined variance"; return; }

	wDiff = wM1 - wM2;
	wSe = sqrt(wS1*wS1/wN1 + wS2*wS2/wN2);
	if (wSe <= 0) { wNote = "zero variance in both groups"; return; }
	wT = wDiff / wSe;
	// Welch-Satterthwaite degrees of freedom
	wDf = pow(wS1*wS1/wN1 + wS2*wS2/wN2, 2)
		/ ( pow(wS1*wS1/wN1, 2)/(wN1-1) + pow(wS2*wS2/wN2, 2)/(wN2-1) );
	wTc = tCrit(wDf);
	wP = pTwoTail(wT);
	wOk = true;
	if (wN1 < 3 || wN2 < 3) wNote = "n<3 in one group - treat the p-value as indicative only";
	if (wP < 0.05 && abs(wDiff) < 0.15) wNote = "significant but smaller than a 1.4-fold change";
}

function logs(v) {
	var i, out;
	out = newArray(0);
	// log10, not ln: the results are back-transformed with pow(10, ...) in
	// section 6, so the base has to match or every fold-change is wrong.
	for (i = 0; i < v.length; i++) if (!isNaN(v[i]) && v[i] > 0) out = Array.concat(out, Math.log10(v[i]));
	return out;
}

/*
   Two-tailed p from the standard normal, Abramowitz & Stegun 26.2.17.
   This is an APPROXIMATION of the t distribution, not the t distribution.
   It is accurate to ~1e-5 for large df and is optimistic (too small) for
   small df, which is the common case here. The 95 % CI on the fold-change is
   the number to report; treat p as a rough ordering, and confirm anything
   that matters in a real statistics package.
*/
function pTwoTail(t) {
	var x, pdf, z, poly;
	if (isNaN(t)) return NaN;
	x = abs(t);
	pdf = exp(-x*x/2) / sqrt(2*3.141592653589793);
	z = 1 / (1 + 0.2316419*x);
	poly = 0.319381530*z - 0.356563782*z*z + 1.781477937*pow(z,3)
		- 1.821255978*pow(z,4) + 1.330274429*pow(z,5);
	return 2 * pdf * poly;
}

/*
   Two-tailed 95 % critical value of t. Step function over a tabulated table:
   it picks the next tabulated df that is >= the actual df, so it is slightly
   conservative. Above 120 df it uses the normal value 1.96.
*/
function tCrit(df) {
	var i, d, t;
	if (isNaN(df)) return 2.0;
	d = floor(df);
	if (d < 1) return NaN;
	td = newArray(1,2,3,4,5,6,7,8,9,10,12,14,16,18,20,24,30,40,60,120);
	tt = newArray(12.706,4.303,3.182,2.776,2.571,2.447,2.365,2.306,2.262,2.228,
		2.179,2.145,2.120,2.101,2.086,2.064,2.042,2.021,2.000,1.980);
	for (i = 0; i < td.length; i++) if (d <= td[i]) return tt[i];
	return 1.96;
}

function medOf(s) {
	var a, i, k, x;
	if (s == "") return NaN;
	a = split(s, ";");
	k = 0;
	for (i = 0; i < a.length; i++) if (!isNaN(num(a[i]))) k++;
	if (k == 0) return NaN;
	x = newArray(k);
	k = 0;
	for (i = 0; i < a.length; i++) if (!isNaN(num(a[i]))) { x[k] = num(a[i]); k++; }
	Array.sort(x);
	return (k % 2 == 1) ? x[(k-1)/2] : 0.5 * (x[k/2 - 1] + x[k/2]);
}

function addReason(i, r) {
	REASON[i] = REASON[i] + (REASON[i]=="" ? "" : ";") + r;
}

function worstWork(img) {
	var i, worst;
	worst = NaN;
	for (i = 0; i < QC_IMG.length; i++) {
		if (QC_IMG[i] != img) continue;
		if (isNaN(QC_WORK[i])) continue;
		if (isNaN(worst) || QC_WORK[i] > worst) worst = QC_WORK[i];
	}
	return worst;
}

function addUnique(arr, v) {
	var i;
	for (i = 0; i < arr.length; i++) if (arr[i] == v) return arr;
	return Array.concat(arr, v);
}

function loadLines(path) {
	var s, all, i, out;
	out = newArray(0);
	if (!File.exists(path)) { LINES = out; return; }
	s = File.openAsString(path);
	all = split(s, "\n");
	for (i = 1; i < all.length; i++) {          // i = 1 skips the header
		if (lengthOf(sTrim(all[i])) > 0) out = Array.concat(out, replace(all[i], "\r", ""));
	}
	LINES = out;
}

function num(s) { return parseFloat(sTrim(s)); }
function say(s) { print(s); File.append(s, logPath); }
function fmt(v) { return isNaN(v) ? "NaN" : d4(v); }
function fmtP(v) { return isNaN(v) ? "NaN" : String.format("%.4g", v); }
function d4(v) { return String.format("%.4f", v); }
function d2(v) { return isNaN(v) ? "NaN" : String.format("%.2f", v); }
function sTrim(s) {
	var a, b, n;
	n = lengthOf(s); a = 0; b = n;
	while (a < b && s.charAt(a) <= 32) a++;
	while (b > a && s.charAt(b - 1) <= 32) b--;
	return (a == 0 && b == n) ? s : substring(s, a, b);
}

function csvLine(fields) {
	var i, s;
	s = "";
	for (i = 0; i < fields.length; i++) s += (i>0 ? "," : "") + fields[i];
	return s;
}

function meanOf(a) {
	var i, s;
	if (a.length == 0) return NaN;
	s = 0; for (i = 0; i < a.length; i++) s += a[i];
	return s / a.length;
}

function sdOf(a) {
	var i, m, s;
	if (a.length < 2) return NaN;
	m = meanOf(a); s = 0;
	for (i = 0; i < a.length; i++) s += (a[i]-m)*(a[i]-m);
	return sqrt(s / (a.length - 1));
}
