/*
 * Make_Samples_Csv.ijm  --  build the samples.csv sidecar from a folder of images
 * ==============================================================================
 *
 * Companion document: Make_Samples_Csv.md
 * Consumed by:        Phase2_Measure.ijm   (Phase2_Measure.md, "Optional samples.csv sidecar")
 *
 * WHAT THIS DOES
 *   Walks a folder, reads the group out of every file name, and writes the
 *   four-column sidecar that Phase2_Measure.ijm expects:
 *
 *       file,group,condition,replicate
 *       20261201_..._sample-A_A.tif,A,na,na
 *
 *   `file` is written as the FULL file name, because Phase2_Measure.ijm matches
 *   that column as a case-insensitive substring of the image name.
 *
 * THE FILE NAME IT UNDERSTANDS
 *
 *   20261201_beas2b-fixed_Ts-15m_40x_4ch_h-05ugml_gfp-pos_pi-10ugml_br_bact-pos_atb-neg_sample-A_A
 *   |                                                                                        | |
 *   +-- date / cells / settings, ignored ----------------------------------------------------+ |
 *                                                                                            | |
 *   groupToken ("sample-") + one letter  ->  group = "A" -------------------------------------+
 *                                                                                              |
 *   trailing "_A"  ->  the FIELD, not a replicate ----------------------------------------------+
 *
 * WHAT IT CANNOT KNOW
 *   The numeric dilution behind A / B / C is not in the file name (idea.md
 *   section 9, open question 4), and the trailing letter is a field within one
 *   well, not a biological replicate. Both columns are therefore written as
 *   `na` and are meant to be filled in by hand afterwards.
 *
 *   Consequence, stated plainly: Phase2_Report.ijm groups its replicate check
 *   by `group|replicate`. With every row at `na` that check collapses to a
 *   single pseudo-replicate per group and tells you nothing. It stays a
 *   placeholder until real replicate labels are entered.
 *
 * USAGE
 *   Script Editor > Run. The #@ lines need Script Mode, not
 *   Plugins > Macros > Run...  Point inputDir at the folder holding the .tif
 *   files, then run Phase2_Measure.ijm on that same folder.
 *
 * NOTE ON SCOPING
 *   The ImageJ macro language has no block scoping: a variable assigned inside
 *   a function is global unless declared with `var`. Every helper below
 *   declares its own locals. FILES is deliberately global - the collectors
 *   append to it.
 */

#@ File (label = "Input directory", style = "directory") inputDir
#@ String (label = "File suffix", value = ".tif") suffix
#@ String (label = "Output file name", value = "samples.csv") outName
#@ Boolean (label = "Overwrite an existing file", value = false) overwrite
#@ Boolean (label = "Include subfolders", value = true) includeSubfolders
#@ String (label = "Group token in the file name", value = "sample-") groupToken
#@ String (label = "Value for the condition column", value = "na") conditionValue
#@ String (label = "Value for the replicate column", value = "na") replicateValue

// ---------------------------------------------------------------------------
// 0.  Where it goes, and may it go there
// ---------------------------------------------------------------------------

// There is no File.newLine in the macro language - File.* dispatches on a fixed
// name list in ij/macro/Functions.java and errors on anything else. A literal
// "\n" is the portable way to write a line break; the tokenizer decodes it.
NL = "\n";

outPath = inputDir + File.separator + outName;
if (File.exists(outPath) && !overwrite) {
	print("Refusing to overwrite " + outPath);
	print("Tick 'Overwrite an existing file' if that is really what you want.");
	exit();
}

// A comma inside a value would split into extra columns, and an empty value
// would be read back as "" rather than as a deliberate "na". Both are silent
// failures downstream, so they are caught here.
if (indexOf(conditionValue, ",") >= 0 || indexOf(replicateValue, ",") >= 0) {
	print("condition and replicate must not contain a comma - the sidecar is comma-separated.");
	exit();
}
if (conditionValue == "" || replicateValue == "") {
	print("condition and replicate must not be empty. Write 'na' if the value is unknown.");
	exit();
}

// ---------------------------------------------------------------------------
// 1.  Collect the file names
// ---------------------------------------------------------------------------
//   Same walk as Phase2_Measure.ijm's processFolder(): Array.sort(getFileList())
//   so the row order is deterministic, and the same case-SENSITIVE suffix test,
//   so the sidecar describes exactly the set of files the measurement pass will
//   open. A ".TIF" is therefore invisible to both - rename it.

FILES = newArray(0);
if (includeSubfolders) collectDeep(inputDir);
else collectFlat(inputDir);

if (FILES.length == 0) {
	print("No files ending in '" + suffix + "' found in " + inputDir);
	print("Nothing written.");
	exit();
}
FILES = Array.sort(FILES);

// ---------------------------------------------------------------------------
// 2.  Read the group out of every name
// ---------------------------------------------------------------------------

GRPS = newArray(0); GCNT = newArray(0);
ROWS = newArray(0); BAD  = newArray(0);
for (i = 0; i < FILES.length; i++) {
	g = groupFromName(FILES[i]);
	if (g == "") {
		BAD = Array.concat(BAD, FILES[i]);
		g = "unknown";
	}
	p = -1;
	for (k = 0; k < GRPS.length; k++) if (GRPS[k] == g) { p = k; break; }
	if (p < 0) {
		GRPS = Array.concat(GRPS, g);
		GCNT = Array.concat(GCNT, 1);
	} else {
		GCNT[p] = GCNT[p] + 1;
	}
	ROWS = Array.concat(ROWS, FILES[i] + "," + g + "," + conditionValue + "," + replicateValue);
}

// Phase2_Measure.ijm matches the `file` column as a case-insensitive SUBSTRING
// of the image name, so two files with the same bare name in different
// subfolders both match the same row and the first one wins. That is the case
// worth reporting; a name that merely contains another is harmless, because
// both then carry the same group anyway.
DUP = newArray(0);
for (i = 1; i < FILES.length; i++)
	if (toLowerCase(FILES[i]) == toLowerCase(FILES[i-1])) DUP = Array.concat(DUP, FILES[i]);

// ---------------------------------------------------------------------------
// 3.  Write it
// ---------------------------------------------------------------------------

s = "file,group,condition,replicate" + NL;
for (i = 0; i < ROWS.length; i++) s += ROWS[i] + NL;
File.saveString(s, outPath);

// ---------------------------------------------------------------------------
// 4.  Say what happened
// ---------------------------------------------------------------------------

print("Wrote " + outPath);
print("  " + ROWS.length + " file(s), " + GRPS.length + " group(s)");
for (k = 0; k < GRPS.length; k++) print("    " + GRPS[k] + ": " + GCNT[k]);

if (BAD.length > 0) {
	print("  WARNING: " + BAD.length + " file(s) had no '" + groupToken + "' followed by a letter.");
	print("           They are written as group 'unknown' and will be pooled together:");
	for (k = 0; k < BAD.length; k++) print("    " + BAD[k]);
}
if (DUP.length > 0) {
	print("  WARNING: " + DUP.length + " duplicated file name(s) across subfolders.");
	print("           The sidecar matches on the bare name, so these rows are ambiguous:");
	for (k = 0; k < DUP.length; k++) print("    " + DUP[k]);
}
if (conditionValue == "na" || replicateValue == "na") {
	print("  NOTE: condition and/or replicate are placeholders ('na').");
	print("        Fill them in by hand before trusting phase2_replicate_check.csv.");
	print("        Leave no column empty - write 'na', not nothing.");
}

// ===========================================================================
//  Folder walks
// ===========================================================================

function collectDeep(dir) {
	var list, j, p;
	list = Array.sort(getFileList(dir));
	for (j = 0; j < list.length; j++) {
		p = dir + File.separator + list[j];
		if (File.isDirectory(p)) collectDeep(p);
		else if (sEndsWith(list[j], suffix)) FILES = Array.concat(FILES, list[j]);
	}
}

function collectFlat(dir) {
	var list, j;
	list = Array.sort(getFileList(dir));
	for (j = 0; j < list.length; j++) {
		if (!File.isDirectory(dir + File.separator + list[j]) && sEndsWith(list[j], suffix))
			FILES = Array.concat(FILES, list[j]);
	}
}

// ===========================================================================
//  Metadata from the file name
// ===========================================================================

/*
   "..._sample-A_A" -> "A". Returns "" when the token is absent or is not
   followed by a letter, so the caller can report it instead of inventing a
   group. The token is matched case-insensitively; the letter is uppercased so
   that "sample-a" and "sample-A" land in the same group.
*/
function groupFromName(name) {
	var b, p, c;
	b = toLowerCase(baseName(name));
	p = indexOf(b, toLowerCase(groupToken));
	if (p < 0) return "";
	p = p + lengthOf(groupToken);
	if (p >= lengthOf(b)) return "";
	c = toUpperCase(substring(b, p, p + 1));
	if (indexOf("ABCDEFGHIJKLMNOPQRSTUVWXYZ", c) < 0) return "";
	return c;
}

// ===========================================================================
//  Small helpers
// ===========================================================================

function baseName(t) {
	var dot;
	dot = lastIndexOf(t, ".");
	return dot > 0 ? substring(t, 0, dot) : t;
}

function sEndsWith(a, b) {
	var n, m;
	n = lengthOf(a); m = lengthOf(b);
	return n >= m && substring(a, n - m, n) == b;
}
