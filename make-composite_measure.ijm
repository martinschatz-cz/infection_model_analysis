run("Set Measurements...", "area mean standard modal min centroid center perimeter bounding fit shape feret's integrated median skewness kurtosis area_fraction stack display redirect=None decimal=9");

imageName=getTitle();
imageName=split(imageName, ".");
run("Stack to Images");
run("Merge Channels...", "c1="+imageName[0]+"-0003 c2="+imageName[0]+"-0002 c5="+imageName[0]+"-0001 create keep");

//nuclei
nuclei=imageName[0]+"-0001";
selectImage(nuclei);

//StarDist 2D
run("Command From Macro", "command=[de.csbdresden.stardist.StarDist2D], args=['input':'"+ nuclei +"', 'modelChoice':'Versatile (fluorescent nuclei)', 'normalizeInput':'true', 'percentileBottom':'1.0', 'percentileTop':'99.8', 'probThresh':'0.5', 'nmsThresh':'0.25', 'outputType':'Both', 'nTiles':'1', 'excludeBoundary':'2', 'roiPosition':'Automatic', 'verbose':'true', 'showCsbdeepProgress':'false', 'showProbAndDist':'false'], process=[false]");
//selectImage("Label Image");

//dead nuclei
selectImage(imageName[0]+"-0003");

//background correction
run("Subtract Background...", "rolling=50 sliding");

//Otsu tresholding
setAutoThreshold("Otsu dark no-reset");
run("Convert to Mask");
run("Invert LUT");

////CSV export
//measure dead nuclei
roiManager("Show All");

run("Clear Results");
roiManager("Measure");
saveAs("Results", "E:/01_PROJEKTY/12_bia_tibor/20261201/20261201/Results"+imageName[0]+"-redBinary.csv");

//measure green signal
selectImage(imageName[0]+"-0002");
roiManager("Show All");

run("Clear Results");
roiManager("Measure");
saveAs("Results", "E:/01_PROJEKTY/12_bia_tibor/20261201/20261201/Results"+imageName[0]+"-green.csv");