/*
 * Phase2_Measure.ijm  --  PHASE 2, STEP 1: brightness measurement pass
 * =====================================================================
 *
 * Companion document: Phase2_Measure.md
 * Design document:    idea.md  (section 4 "Step 5", section 11)
 *
 * WHAT THIS DOES
 *   Batch-measures the GFP (bacteria) and PI (dead-nuclei) brightness of every
 *   nucleus, plus the cell-free background and the whole field, for every image
 *   in a folder. It writes plain CSV tables. It does NOT threshold, classify,
 *   normalise or test anything - that is Phase2_Report.ijm's job.
 *
 *   Phase 1 (the dead / live call from a single fixed PI threshold) is a
 *   separate question and is deliberately not repeated here.
 *
 * THE FOUR RULES THIS MACRO EXISTS TO ENFORCE  (idea.md section 3)
 *   1. Measure RAW pixels. No "Subtract Background...", no rolling ball.
 *      A 50 px rolling ball is ~31 um wide - about one cell - so it removes
 *      the cell itself, and it removes a different amount from a sparse field
 *      than from a dense one. Background is measured separately and subtracted
 *      arithmetically downstream, in Phase2_Report.ijm.
 *   2. Background is measured per image, in the same image, on cell-free
 *      regions, and written into every row, so the correction can be redone
 *      later without re-opening a single pixel.
 *   3. Nothing is clipped and nothing is clamped at zero. Saturation is
 *      *reported*, not silently fixed.
 *   4. Green and red are never compared to each other. They are measured side
 *      by side, in separate columns, on the same ROIs. Laser powers differ a
 *      lot (488 nm 20 %, 561 nm 7 %, 405 nm 3 %), so a green/red intensity
 *      ratio would be meaningless.
 *
 * WHAT YOU NEED INSTALLED
 *   Fiji with the StarDist 2D plugin (the same one Process_Folder.ijm uses).
 *   Without StarDist set useStarDist=false - nuclei are then found with an
 *   Otsu threshold on CH1. That is a fallback for SEGMENTATION only.
 *
 * USAGE
 *   Plugins > Macros > Run..., or drag into the Script Editor and press Run.
 *   Run Phase2_Measure.ijm first, then Phase2_Report.ijm on the same output
 *   folder.
 *
 * NOTE ON SCOPING
 *   The ImageJ macro language makes every variable assigned inside a function
 *   GLOBAL unless it is declared with `var`. Every local below is therefore
 *   declared explicitly; without that, a loop counter in one helper silently
 *   rewinds the loop in another.
 */

#@ File (label = "Input directory", style = "directory") inputDir
#@ File (label = "Output directory", style = "directory") outputDir
#@ String (label = "File suffix", value = ".tif") suffix
#@ String (label = "Channel order (nuclei,GFP,PI)", value = "1,2,3") channelOrder
#@ Number (label = "Pixel size (um/px)", value = 0.6198) pixelSize
#@ Number (label = "ADC ceiling (ADU)", value = 4095) satCeiling
#@ Number (label = "Working ceiling (ADU)", value = 3200) workCeiling
#@ Number (label = "k for limit of detection", value = 3) kLoD
#@ Number (label = "Background ROI diameter (um)", value = 25) bgDiam
#@ Number (label = "Background ROIs per image", value = 5) nBgRois
#@ Number (label = "Min nucleus area (um2)", value = 20) minArea
#@ Number (label = "Max nucleus area (um2)", value = 4000) maxArea
#@ Boolean (label = "Use StarDist for nuclei", value = true) useStarDist
#@ Boolean (label = "Batch mode (no windows)", value = false) batchMode

// ---------------------------------------------------------------------------
// 0.  Output paths and headers
// ---------------------------------------------------------------------------

NUC_CSV    = "phase2_per_nucleus.csv";
FIELD_CSV  = "phase2_per_field.csv";
QC_CSV     = "phase2_qc.csv";
GLOBAL_CSV = "phase2_global.csv";
LOG_TXT    = "phase2_measure_log.txt";

NUC_HEADER = "image,group,condition,replicate,field,roi_index,"
	+ "nuc_area_um2,nuc_area_px,"
	+ "gfp_mean,gfp_median,gfp_intden,gfp_max,"
	+ "pi_mean,pi_median,pi_intden,pi_max,"
	+ "bg_gfp_mean,bg_gfp_sd,bg_pi_mean,bg_pi_sd";

// 23 columns. Two more (gfp_lod, gfp_areafraction_global) are appended after
// the loop because the global threshold is only known once every image has
// been seen. The indices are documented here because section 3 relies on them.
FIELD_HEADER = "image,group,condition,replicate,field,n_nuclei,fov_area_um2,"   // 0-6
	+ "fov_gfp_mean,fov_gfp_median,fov_gfp_sd,fov_gfp_max,fov_gfp_intden,"      // 7-11
	+ "fov_pi_mean,fov_pi_median,fov_pi_sd,fov_pi_max,fov_pi_intden,"           // 12-16
	+ "nuclei_area_fraction,"                                                    // 17
	+ "bg_gfp_mean,bg_gfp_sd,bg_pi_mean,bg_pi_sd,n_bg_rois";                     // 18-22

QC_HEADER = "image,channel,max,median,frac_at_ceiling,frac_above_work,mean,sd,"
	+ "n_bg_rois,bg_mean,bg_sd,n_nuclei";

nucPath    = outputDir + File.separator + NUC_CSV;
fieldPath  = outputDir + File.separator + FIELD_CSV;
qcPath     = outputDir + File.separator + QC_CSV;
globalPath = outputDir + File.separator + GLOBAL_CSV;
logPath    = outputDir + File.separator + LOG_TXT;

// File.* dispatches on a fixed name list in ij/macro/Functions.java: there is
// no File.deleteFile and no File.newLine. File.delete returns "1"/"0" and is
// harmless when the file is absent; the result is assigned to a throwaway
// variable because a bare call would print it to the Log window.
// A literal "\n" is the portable line break; File.append adds one itself, so
// append calls below pass the row WITHOUT a trailing newline.
NL = "\n";

// File.append creates the file but not the folder, and it raises a macro error
// if the folder is missing. Fail here with a readable message instead of on
// the first header write.
if (!File.isDirectory(outputDir)) {
	print("Output directory does not exist: " + outputDir);
	print("Create it first, or pick an existing folder in the dialog.");
	exit();
}

delOk = File.delete(nucPath);
delOk = File.delete(fieldPath);
delOk = File.delete(qcPath);
delOk = File.delete(globalPath);
delOk = File.delete(logPath);
File.append(NUC_HEADER, nucPath);
File.append(FIELD_HEADER, fieldPath);
File.append(QC_HEADER, qcPath);

chOrder = split(channelOrder, ",");
if (chOrder.length < 3) { say("channelOrder must list three numbers."); exit(); }
CH_NUC = parseInt(sTrim(chOrder[0]));
CH_GFP = parseInt(sTrim(chOrder[1]));
CH_PI  = parseInt(sTrim(chOrder[2]));

PIX2  = pixelSize * pixelSize;
NBINS = floor(satCeiling) + 1;

// Field rows are held in memory (one string per image) until the pooled
// threshold is known. Per-image GFP histograms are held too, so the
// whole-field "fraction of pixels above the global threshold" is computed from
// the real distribution instead of being guessed from mean and SD.
fieldRows = newArray(0);
histData  = newArray(0);   // NBINS counts per image, concatenated
histTotal = newArray(0);   // total pixel count per image

// ---------------------------------------------------------------------------
// 1.  Optional sample table
// ---------------------------------------------------------------------------
//   samples.csv, in the INPUT directory, maps a file name onto the biological
//   metadata the pixels cannot know:
//
//     file,group,condition,replicate
//     2024-01-15_sample-A_01_D.tif,A,1:100,donor-1
//
//   Without it, the group is guessed from the file name (groupOf()) and the
//   replicate falls back to the trailing field letter. That is enough to start,
//   but it is not a substitute: the replicate is the unit of inference
//   (idea.md section 7) and it cannot be recovered from a file name unless you
//   really did image exactly one field per well.

smpFile = newArray(0); smpGroup = newArray(0);
smpCond = newArray(0); smpRep   = newArray(0);
sidecar = inputDir + File.separator + "samples.csv";
if (File.exists(sidecar)) {
	lines = split(File.openAsString(sidecar), "\n");
	for (i = 1; i < lines.length; i++) {
		f = split(sTrim(lines[i]), ",");
		if (f.length < 2) continue;
		smpFile  = Array.concat(smpFile,  sTrim(f[0]));
		smpGroup = Array.concat(smpGroup, sTrim(f[1]));
		smpCond  = Array.concat(smpCond,  f.length>2 ? sTrim(f[2]) : "na");
		smpRep   = Array.concat(smpRep,   f.length>3 ? sTrim(f[3]) : "na");
	}
	say("samples.csv: " + smpFile.length + " rows loaded.");
} else {
	say("samples.csv not found - group/condition/replicate will be guessed from file names.");
}

// ---------------------------------------------------------------------------
// 2.  Run
// ---------------------------------------------------------------------------

if (batchMode) setBatchMode(true);
close("*");
nDone = 0;
processFolder(inputDir);
if (batchMode) setBatchMode(false);

if (nDone == 0) {
	say("No files with suffix '" + suffix + "' were found in " + inputDir);
	exit();
}

// ---------------------------------------------------------------------------
// 3.  Pooled global GFP threshold, then write the field table
// ---------------------------------------------------------------------------
//   idea.md section 4 Step 5: the whole-field "fraction of pixels that look
//   like bacteria" number must use ONE threshold for the whole experiment, not
//   a per-image Otsu. A per-image threshold is a function of that image's own
//   composition, so it quietly removes the very difference being measured
//   (idea.md section 6). Here it is pooled background mean + k * pooled
//   background SD.

pooledBgMean = NaN; pooledBgSd = NaN; pooledBgN = 0;
sumMean = 0; sumSd = 0;
for (i = 0; i < fieldRows.length; i++) {
	f = split(fieldRows[i], ",");
	if (parseInt(f[22]) < 1) continue;
	sumMean += parseFloat(f[18]);
	sumSd   += parseFloat(f[19]);
	pooledBgN++;
}
if (pooledBgN > 0) {
	pooledBgMean = sumMean / pooledBgN;
	pooledBgSd   = sumSd / pooledBgN;
}
globalLod = pooledBgMean + kLoD * pooledBgSd;

for (i = 0; i < fieldRows.length; i++) {
	gfpAreaFrac = NaN;
	if (!isNaN(globalLod) && i < histTotal.length && histTotal[i] > 0) {
		above = 0;
		base = i * NBINS;
		// bin b holds the integer value b, so "strictly above the LoD"
		// starts at floor(LoD)+1. Clamp in case the background is so low
		// that the LoD rounds to zero or below.
		startBin = floor(globalLod) + 1;
		if (startBin < 1) startBin = 1;
		for (b = startBin; b < NBINS; b++) above += histData[base + b];
		gfpAreaFrac = above / histTotal[i];
	}
	fieldRows[i] = fieldRows[i] + "," + fmt(globalLod) + "," + fmt(gfpAreaFrac);
	File.append(fieldRows[i], fieldPath);
}

File.saveString(
	"key,value" + NL +
	"pooled_bg_gfp_mean," + fmt(pooledBgMean) + NL +
	"pooled_bg_gfp_sd,"   + fmt(pooledBgSd)   + NL +
	"n_images_with_background," + pooledBgN + NL +
	"k_lod," + kLoD + NL +
	"gfp_lod," + fmt(globalLod) + NL +
	"pixel_size_um_per_px," + pixelSize + NL +
	"adc_ceiling_adu," + satCeiling + NL +
	"working_ceiling_adu," + workCeiling + NL +
	"channel_order," + channelOrder + NL +
	"stardist," + useStarDist + NL +
	"n_images," + nDone + NL +
	"note,pooled_bg_gfp_sd is the MEAN of the per-image background SDs. For a per-field limit of detection use that field's own bg_gfp_sd from " + FIELD_CSV + NL,
	globalPath
);

say("Done. " + nDone + " images -> " + outputDir);
say("Global GFP limit of detection = " + fmt(globalLod)
	+ " ADU (bg " + fmt(pooledBgMean) + " + " + kLoD + " x sd " + fmt(pooledBgSd) + ")");

// ===========================================================================
//  Folder walk  (same pattern as Process_Folder.ijm)
// ===========================================================================

function processFolder(dir) {
	var list, j, p;
	list = Array.sort(getFileList(dir));
	for (j = 0; j < list.length; j++) {
		p = dir + File.separator + list[j];
		if (File.isDirectory(p)) {
			processFolder(p);
		} else if (sEndsWith(list[j], suffix)) {
			measureFile(p, list[j]);
		}
	}
}

// ===========================================================================
//  One image
// ===========================================================================

function measureFile(path, name) {
	var title, base, tNuc, tGfp, tPi, scale, imgW, imgH, imgC, imgS, imgF;
	var labelTitle, nNuc, nucFrac, gBg, gSd, pBg, pSd, n, r;
	var labHist, labTotal, labOn, li;
	var areA, gMeanA, gMedA, gMaxA, gIntA, pMeanA, pMedA, pMaxA, pIntA;
	var gFovMean, gFovSd, gFovMax, gFovMedian, gFovIntden;
	var pFovMean, pFovSd, pFovMax, pFovMedian, pFovIntden;
	var gfpHist, gfpTotal, fovAreaUm2, nucRows;

	close("*");
	open(path);
	if (isNaN(getImageID())) { say("could not open " + name); return; }
	title = getTitle();
	base  = baseName(title);

	if (nSlices < 2) {
		say("SKIP " + name + " - not a multi-slice stack (nSlices=" + nSlices + ")");
		return;
	}

	// --- split the stack into one image per channel ------------------------
	// "Stack to Images" names the slices "<nameWithoutExtension>-0001", ...
	// which is the behaviour Process_Folder.ijm relies on. CH4 (transmitted
	// light) is never selected, so it is simply discarded.
	run("Stack to Images");
	tNuc = base + "-000" + CH_NUC;
	tGfp = base + "-000" + CH_GFP;
	tPi  = base + "-000" + CH_PI;
	if (!isOpen(tNuc) || !isOpen(tGfp) || !isOpen(tPi)) {
		say("SKIP " + name + " - channels " + CH_NUC + "/" + CH_GFP + "/" + CH_PI
			+ " are not all present (nSlices=" + nSlices + ")");
		close("*");
		return;
	}

	// --- calibration -------------------------------------------------------
	// Set Scale once per channel so Area comes back in um2 and nothing leaves
	// this macro in uncalibrated pixels.
	scale = "distance=1 known=" + pixelSize + " unit=um";
	selectWindow(tNuc); run("Set Scale...", scale);
	selectWindow(tGfp); run("Set Scale...", scale);
	selectWindow(tPi);  run("Set Scale...", scale);

	// --- QC + whole-field statistics, from RAW pixels ----------------------
	// idea.md section 4 Step 1. If the acquisition settings were not identical
	// across samples, this is the first place it shows up.
	// Everything (mean, sd, min, max, median, integrated density) is derived
	// from the histogram, so no ambiguous ImageJ statistics call is involved
	// and the median is exact rather than interpolated.
	histStats(tNuc);
	File.append(qcLine(name, "nuclei"), qcPath);

	histStats(tGfp);
	qcG = qcLine(name, "gfp");
	gFovMean = hsMean; gFovSd = hsSd; gFovMax = hsMax; gFovMedian = hsMedian;
	gFovIntden = hsIntden;
	gfpHist = hsHist; gfpTotal = hsTotal;
	File.append(qcG, qcPath);

	histStats(tPi);
	File.append(qcLine(name, "pi"), qcPath);
	pFovMean = hsMean; pFovSd = hsSd; pFovMax = hsMax; pFovMedian = hsMedian;
	pFovIntden = hsIntden;

	fovAreaUm2 = hsTotal * PIX2;

	// --- nuclei segmentation ----------------------------------------------
	roiManager("Reset");
	selectWindow(tNuc);
	labelTitle = "";
	if (useStarDist) {
		run("Command From Macro", "command=[de.csbdresden.stardist.StarDist2D], "
			+ "args=['input':'" + tNuc + "', "
			+ "'modelChoice':'Versatile (fluorescent nuclei)', "
			+ "'normalizeInput':'true', 'percentileBottom':'1.0', 'percentileTop':'99.8', "
			+ "'probThresh':'0.5', 'nmsThresh':'0.25', "
			+ "'outputType':'Both', 'nTiles':'1', 'excludeBoundary':'2', "
			+ "'roiPosition':'Automatic', 'verbose':'false', "
			+ "'showCsbdeepProgress':'false', 'showProbAndDist':'false'], process=[false]");
		labelTitle = findLabelWindow();
		nNuc = roiManager("count");
	} else {
		// Fallback for SEGMENTATION only. Using Otsu for the red dead/live call
		// would make the classifier a function of the sample's own composition -
		// idea.md section 6 explains why that is fatal.
		selectWindow(tNuc);
		setAutoThreshold("Otsu dark");
		run("Convert to Mask");
		run("Analyze Particles...", "size=" + minArea + "-" + maxArea + " show=Nothing add");
		nNuc = roiManager("count");
	}
	if (nNuc == 0) {
		say("SKIP " + name + " - no nuclei found");
		close("*");
		return;
	}

	// Nuclear area fraction = labelled pixels / all pixels. Taken from the
	// label-image histogram, NOT from mean/max: a label image holds 1..N, so
	// its mean is a weighted jumble of the labels, not a coverage.
	nucFrac = NaN;
	if (labelTitle != "") {
		selectWindow(labelTitle);
		run("Select None");
		// getHistogram(values, counts, nBins[, histMin, histMax]): the first
		// argument receives the bin values and may be 0 when only the counts
		// are wanted. We need bin index == label id, which is only true if the
		// bins span a fixed range in raw ADU - without histMin/histMax ImageJ
		// bins between the image's own min and max and the index is scaled.
		// 16-bit: 65536 bins hits ImageJ's raw-histogram fast path (index ==
		// pixel value, histMin/histMax ignored). 32-bit: pass the range
		// explicitly so binSize == 1. 8-bit: 256 bins already span 0..255.
		if (bitDepth() == 8) {
			getHistogram(0, labHist, 256);
		} else if (bitDepth() == 16) {
			getHistogram(0, labHist, 65536);
		} else {
			getHistogram(0, labHist, 65536, 0, 65535);
		}
		labTotal = 0; labOn = 0;
		for (li = 0; li < labHist.length; li++) {
			labTotal += labHist[li];
			if (li > 0) labOn += labHist[li];
		}
		if (labTotal > 0) nucFrac = labOn / labTotal;
		run("Select None");
	}

	// --- cell-free background ROIs ----------------------------------------
	// Random discs that touch no nucleus. Screened against the ROIs the
	// segmenter actually produced, so "cell-free" means "the segmenter found
	// nothing here", not "I hope nothing is here".
	selectWindow(tNuc);
	getDimensions(imgW, imgH, imgC, imgS, imgF);
	findBackgroundRois(tNuc, imgW, imgH);   // sets bgN, bgX, bgY, bgD

	gBg = bgStat(tGfp, 1);  gSd = bgStat(tGfp, 2);
	pBg = bgStat(tPi, 1);   pSd = bgStat(tPi, 2);

	// --- per-nucleus measurement, RAW pixels ------------------------------
	// roiManager("Measure") APPENDS to the Results table, so the table is
	// cleared between channels, and every value is read back by column HEADING
	// so a change in column order cannot corrupt the output.
	run("Set Measurements...", "area mean min max median integrated raw stack display redirect=None decimal=4");

	run("Clear Results");
	selectWindow(tGfp);
	roiManager("Measure");
	areA = getResultsColumn("Area");
	gMeanA = getResultsColumn("Mean");
	gMedA  = getResultsColumn("Median");
	gMaxA  = getResultsColumn("Max");
	gIntA  = getResultsColumn("RawIntDen");
	n = nResults;

	run("Clear Results");
	selectWindow(tPi);
	roiManager("Measure");
	pMeanA = getResultsColumn("Mean");
	pMedA  = getResultsColumn("Median");
	pMaxA  = getResultsColumn("Max");
	pIntA  = getResultsColumn("RawIntDen");
	run("Clear Results");

	// Math.min takes exactly two arguments, so the three-way minimum is nested.
	n = Math.min(Math.min(n, nResults), nNuc);
	nucRows = "";
	for (r = 0; r < n; r++) {
		if (r > 0) nucRows += NL;
		nucRows = nucRows + csvLine(newArray(
			name, groupOf(name), conditionOf(name), replicateOf(name), fieldOf(name), r,
			fmt(areA[r]), fmt(areA[r] / PIX2),
			fmt(gMeanA[r]), fmt(gMedA[r]), fmt(intdenOf(gIntA[r], gMeanA[r], areA[r])), fmt(gMaxA[r]),
			fmt(pMeanA[r]), fmt(pMedA[r]), fmt(intdenOf(pIntA[r], pMeanA[r], areA[r])), fmt(pMaxA[r]),
			fmt(gBg), fmt(gSd), fmt(pBg), fmt(pSd)
		));
	}
	// File.append adds the newline itself, so nucRows must not end with one.
	if (n > 0) File.append(nucRows, nucPath);

	// --- per-field row (kept in memory, written in section 3) --------------
	fieldRows = Array.concat(fieldRows, csvLine(newArray(
		name, groupOf(name), conditionOf(name), replicateOf(name), fieldOf(name), n,
		fmt(fovAreaUm2),
		fmt(gFovMean), fmt(gFovMedian), fmt(gFovSd), fmt(gFovMax), fmt(gFovIntden),
		fmt(pFovMean), fmt(pFovMedian), fmt(pFovSd), fmt(pFovMax), fmt(pFovIntden),
		fmt(nucFrac),
		fmt(gBg), fmt(gSd), fmt(pBg), fmt(pSd), bgN
	)));

	// keep the GFP histogram for the pooled threshold pass
	histData  = Array.concat(histData, gfpHist);
	histTotal = Array.concat(histTotal, gfpTotal);

	// --- QC rows for background and nucleus count -------------------------
	File.append(bgQcLine(name, "gfp_bg", gBg, gSd, n), qcPath);
	File.append(bgQcLine(name, "pi_bg",  pBg, pSd, n), qcPath);

	nDone++;
	say("[" + nDone + "] " + name + "  nuclei=" + n
		+ "  gfp_mean=" + fmt(gFovMean) + "  pi_mean=" + fmt(pFovMean)
		+ "  bg_gfp=" + fmt(gBg) + " (n=" + bgN + ")");
	close("*");
}

// ===========================================================================
//  Histogram statistics
// ===========================================================================

/*
   Selects the whole image, takes the histogram, and fills:
     hsMean hsSd hsMin hsMax hsMedian hsIntden hsAtCeil hsAboveWork hsHist hsTotal
   Doing it all from the histogram means one API call (getHistogram) instead of
   several with version-dependent argument lists, and the median and the
   saturation fractions are then exact counts rather than estimates.

   getHistogram(values, counts, nBins[, histMin, histMax]) - "values" takes the
   bin values and is set to 0 here because only the counts are wanted. Passing
   the explicit 0..satCeiling range is load bearing: without it ImageJ bins
   between the image's own min and max, so binSize = (histMax-histMin+1)/nBins
   is not 1 and bin index is no longer the ADU. With histMin=0, histMax=4095 and
   NBINS=4096, binSize == 1 and index == ADU exactly, which is what every
   arithmetic loop below assumes. Set Scale is a pixel-width-only calibration
   (no value function), so Calibration.getRawValue() is the identity and the
   histogram really is in raw ADU.
*/
function histStats(title) {
	var i, hist, total, s, cum, target;
	selectWindow(title);
	run("Select None");        // measure the whole frame, never a leftover selection
	if (bitDepth() == 8) {
		getHistogram(0, hist, 256);
	} else {
		getHistogram(0, hist, NBINS, 0, satCeiling);
	}
	total = 0;
	for (i = 0; i < hist.length; i++) total += hist[i];
	hsTotal = total;
	hsHist  = hist;
	if (total <= 0) {
		hsMean = NaN; hsSd = NaN; hsMin = NaN; hsMax = NaN;
		hsMedian = NaN; hsIntden = NaN; hsAtCeil = NaN; hsAboveWork = NaN;
		return;
	}
	s = 0;
	for (i = 0; i < hist.length; i++) s += i * hist[i];
	hsMean = s / total;
	hsIntden = s;
	s = 0;
	for (i = 0; i < hist.length; i++) s += (i - hsMean) * (i - hsMean) * hist[i];
	hsSd = total > 1 ? sqrt(s / (total - 1)) : 0;
	hsMin = 0; hsMax = 0;
	for (i = 0; i < hist.length; i++) { if (hist[i] > 0) { hsMin = i; break; } }
	for (i = hist.length - 1; i >= 0; i--) { if (hist[i] > 0) { hsMax = i; break; } }
	target = 0.5 * total;
	cum = 0; hsMedian = hist.length - 1;
	for (i = 0; i < hist.length; i++) {
		cum += hist[i];
		if (cum >= target) { hsMedian = i; break; }
	}
	hsAtCeil = 0; hsAboveWork = 0;
	// Note: with an explicit histMax, ImageJ clamps the count to pixels at or
	// below satCeiling, so hsTotal is the number of pixels in 0..satCeiling.
	// For the 12-bit data here (max 4095) that is every pixel. If a genuine
	// 16-bit file were fed in, hsTotal - and so the FOV area - would be
	// understated; raise satCeiling to 65535 in that case.
	for (i = 0; i < hist.length; i++) {
		if (i >= satCeiling) hsAtCeil += hist[i];
		if (i > workCeiling) hsAboveWork += hist[i];
	}
	hsAtCeil = hsAtCeil / total;
	hsAboveWork = hsAboveWork / total;
	if (hsAtCeil > 0.001) {
		say("  QC WARNING " + title + ": " + d2(100*hsAtCeil)
			+ " % of pixels at the ADC ceiling " + satCeiling);
	}
	if (hsAboveWork > 0.05) {
		say("  QC WARNING " + title + ": " + d2(100*hsAboveWork)
			+ " % of pixels above the working ceiling " + workCeiling);
	}
	run("Select None");
}

function qcLine(name, label) {
	return csvLine(newArray(name, label, fmt(hsMax), fmt(hsMedian), fmt(hsAtCeil),
		fmt(hsAboveWork), fmt(hsMean), fmt(hsSd), "na", "na", "na", "na"));
}

function bgQcLine(name, label, m, sd, nnuc) {
	return csvLine(newArray(name, label, "na", "na", "na", "na", "na", "na",
		bgN, fmt(m), fmt(sd), nnuc));
}

// ===========================================================================
//  Cell-free background ROIs
// ===========================================================================

/*
   Drops nBgRois discs of diameter bgDiam (um) at random positions that
   (a) lie fully inside the frame, (b) touch no nucleus and
   (c) do not overlap each other. Sets the globals bgN, bgX[], bgY[], bgD[].

   "Touches no nucleus" is tested against the bounding boxes of the ROIs the
   segmenter actually produced, which works for both the StarDist and the Otsu
   path and needs no pixel access (getPixel(x, y) is 8-bit only, and the StarDist
   label image is 16-bit). Bounding boxes are deliberately conservative: a
   round nucleus inside a square box leaves the disc further away from the cell
   than the strict minimum, which is the safe direction for a background ROI.

   If nothing can be placed, bgN = 0 and the caller writes NaN, which
   Phase2_Report.ijm treats as a QC failure. There is deliberately no fallback
   to "just use the image mean" - that would mix the cells into their own
   background and would flatter the sparsest group the most.
*/
function findBackgroundRois(nucTitle, w, h) {
	var d, r, i, tries, x, y, bx, by, bw, bh;
	bgN = 0; bgX = newArray(0); bgY = newArray(0); bgD = newArray(0);
	boxX0 = newArray(0); boxY0 = newArray(0); boxX1 = newArray(0); boxY1 = newArray(0);
	d = bgDiam / pixelSize;
	r = d / 2;
	if (d >= Math.min(w, h)) {
		say("  background ROI diameter does not fit the frame - using 0 background ROIs");
		return;
	}

	// collect nucleus bounding boxes (in pixels) from the ROI manager
	selectWindow(nucTitle);
	for (i = 0; i < roiManager("count"); i++) {
		roiManager("Select", i);
		getSelectionBounds(bx, by, bw, bh);
		boxX0 = Array.concat(boxX0, bx); boxY0 = Array.concat(boxY0, by);
		boxX1 = Array.concat(boxX1, bx + bw); boxY1 = Array.concat(boxY1, by + bh);
	}
	run("Select None");

	tries = 0;
	while (bgX.length < nBgRois && tries < 400 * Math.max(1, nBgRois)) {
		tries++;
		x = r + random() * (w - 2*r);
		y = r + random() * (h - 2*r);
		if (occupied(x, y, r)) continue;
		if (overlaps(bgX, bgY, x, y, d)) continue;
		bgX = Array.concat(bgX, x);
		bgY = Array.concat(bgY, y);
		bgD = Array.concat(bgD, d);
	}
	if (bgX.length < nBgRois) {
		say("  only " + bgX.length + " of " + nBgRois + " background ROIs could be placed");
	}
	bgN = bgX.length;
}

/*
   Disc (x,y,r) vs every nucleus bounding box. The disc is rejected if its
   centre falls within distance r of a box, i.e. if the disc could overlap it.
*/
function occupied(x, y, r) {
	var i;
	for (i = 0; i < boxX0.length; i++) {
		if (x + r > boxX0[i] && x - r < boxX1[i]
		&&  y + r > boxY0[i] && y - r < boxY1[i]) return true;
	}
	return false;
}

function overlaps(xs, ys, x, y, d) {
	var i;
	for (i = 0; i < xs.length; i++) {
		if (sqrt(pow(xs[i]-x, 2) + pow(ys[i]-y, 2)) < d) return true;
	}
	return false;
}

/*
   which = 1 -> mean of the discs, 2 -> SD BETWEEN the discs.
   The disc is re-drawn on the target image every time: in ImageJ a selection
   belongs to one image, so a disc drawn on CH1 does not exist on CH2.
   The SD between discs is the number that matters - it is how much the
   background estimate itself could move, and it feeds the limit of detection.
*/
function bgStat(title, which) {
	var i, vals, a, m, mn, mx, mode;
	if (bgN == 0) return NaN;
	vals = newArray(0);
	for (i = 0; i < bgN; i++) {
		selectWindow(title);
		run("Select None");
		makeOval(bgX[i]-bgD[i]/2, bgY[i]-bgD[i]/2, bgD[i], bgD[i]);
		getStatistics(a, m, mn, mx, mode);
		vals = Array.concat(vals, m);
	}
	selectWindow(title);
	run("Select None");
	return which == 1 ? meanOf(vals) : sdOf(vals);
}

// ===========================================================================
//  Metadata from file names (fallback when there is no samples.csv)
// ===========================================================================

function groupOf(name) {
	var i, b, p;
	for (i = 0; i < smpFile.length; i++) if (nameMatches(name, smpFile[i])) return smpGroup[i];
	b = toLowerCase(baseName(name));
	p = indexOf(b, "sample-");
	if (p >= 0 && p + 8 <= lengthOf(b)) return toUpperCase(substring(b, p+7, p+8));
	return "unknown";
}

function conditionOf(name) {
	var i;
	for (i = 0; i < smpFile.length; i++) if (nameMatches(name, smpFile[i])) return smpCond[i];
	return "na";
}

function replicateOf(name) {
	var i, f;
	for (i = 0; i < smpFile.length; i++) if (nameMatches(name, smpFile[i])) return smpRep[i];
	f = fieldOf(name);
	return f == "" ? "na" : "field-" + f;   // proxy only - see the header note
}

/*
   Trailing "_X" letter, e.g. "..._01_D.tif" -> "D". Whether that letter really
   is a field identifier is an open question in idea.md section 9, so it is
   only ever used as a fallback.
*/
function fieldOf(name) {
	var b, last;
	b = baseName(name);
	if (lengthOf(b) < 2) return "";
	// s.charAt(i) returns a character CODE, not a string, so slice with substring
	// and test membership in an explicit alphabet rather than comparing strings.
	last = toUpperCase(substring(b, lengthOf(b)-1, lengthOf(b)));
	if (substring(b, lengthOf(b)-2, lengthOf(b)-1) != "_") return "";
	if (indexOf("ABCDEFGHIJKLMNOPQRSTUVWXYZ", last) < 0) return "";
	return last;
}

function nameMatches(name, wanted) {
	return indexOf(toLowerCase(name), toLowerCase(wanted)) >= 0;
}

// ===========================================================================
//  Small helpers
// ===========================================================================

function say(s) { print(s); File.append(s, logPath); }
function fmt(v) { return isNaN(v) ? "NaN" : d4(v); }
function d4(v)  { return String.format("%.4f", v); }
function d2(v)  { return isNaN(v) ? "NaN" : String.format("%.2f", v); }
function sTrim(s) {
	var a, b, n;
	n = lengthOf(s); a = 0; b = n;
	// s.charAt(i) yields the numeric character code, which is what the <=32 test wants.
	while (a < b && s.charAt(a) <= 32) a++;
	while (b > a && s.charAt(b - 1) <= 32) b--;
	return (a == 0 && b == n) ? s : substring(s, a, b);
}
function sEndsWith(a, b) {
	var n, m;
	n = lengthOf(a); m = lengthOf(b);
	return n >= m && substring(a, n - m, n) == b;
}

function csvLine(fields) {
	var i, s;
	s = "";
	for (i = 0; i < fields.length; i++) s += (i>0 ? "," : "") + fields[i];
	return s;
}

function getResultsColumn(heading) {
	var i, out;
	out = newArray(nResults);
	for (i = 0; i < nResults; i++) out[i] = getResult(heading, i);
	return out;
}

/*
   RawIntDen is the true sum of pixel values inside the ROI. If the Fiji build
   does not offer it, fall back to mean x area, which is the same thing up to
   the rounding of partial edge pixels.
*/
function intdenOf(raw, m, a) {
	if (!isNaN(raw) && raw > 0) return raw;
	if (isNaN(m) || isNaN(a)) return NaN;
	return m * a / PIX2;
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

function baseName(t) {
	var dot;
	dot = lastIndexOf(t, ".");
	return dot > 0 ? substring(t, 0, dot) : t;
}

/*
   StarDist's "Label Image" output is not reliably titled "Label Image" - it is
   often "Label Image (titled)" or gets a numeric suffix when a previous one is
   still open. Search the window list instead of assuming.
*/
function findLabelWindow() {
	var i, list;
	list = getList("window.titles");
	if (list == null) return "";
	for (i = 0; i < list.length; i++) {
		if (indexOf(list[i], "Label Image") == 0) return list[i];
	}
	return "";
}
