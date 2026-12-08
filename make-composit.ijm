imageName=getTitle();
imageName=split(imageName, ".");
run("Stack to Images");
run("Merge Channels...", "c1="+imageName[0]+"-0003 c2="+imageName[0]+"-0002 c5="+imageName[0]+"-0001 create keep");
Stack.setDisplayMode("color");