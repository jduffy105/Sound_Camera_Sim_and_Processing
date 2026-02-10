%This file is used to create approximations of the point-spread function given a microphone array geometry. 
%it's not great for actual signal processing, but is good for some quick intuition about array shapes
%and is fast enough to generate animations sweeping many layouts.  

stuff = 1; %just lets the following functions init before we start really running the script

function bark = Barker(Fq,Fs,cPC,num) % create 180 degree phase-shift barker codes.  This was mainly copied from time-domain analysis and isn't really used in this file
	switch num
		  case 2
			code = [1 -1];
		  case 3
			code = [1 1 -1];
		  case 4
			code = [1 1 -1 1];
		  case 5
			code = [1 1 1 -1 1];
		  case 7
			code = [1 1 1 -1 -1 1 -1];
		  case 11
			code = [1 1 1 -1 -1 -1 1 -1 -1 1 -1];
		  case 13
			code = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];
		  otherwise
			error("Illegal size barker code!")
	end
	N = fix(Fs*num*cPC/(Fq));
	bark = zeros(1,N);
	factor = 2*3.14159265358979*Fq/Fs;
	for i=1:N
		n = fix((i*num)/N)+1;
		if n > num
			n = num;
		end
		bark(1,i) = sin(factor*i)*code(n);
	end
end

function f = filter2d(siz, freq)  % siz must be an odd number.  Creates a 2D high pass filter. 
	so2 = floor(siz/2);
	rng = (1:so2) * freq;
	cwave = sin(rng) ./ rng;
	mwave = flip(cwave);
	bwave = cat(2,mwave,[1],cwave);
	f = bwave' * bwave;
	f = f - mean(mean(f));
endfunction


function r = magSq(x,y)
	r = x*x+y*y;
endfunction

function r = cmag(x,y)
	r = sqrt(x*x+y*y);
endfunction

function r = dist3d(p1,p2)
	r = sqrt( ((p1(1)-p2(1)) * (p1(1)-p2(1)) ) + ((p1(2)-p2(2)) * (p1(2)-p2(2)) ) + ((p1(3)-p2(3)) * (p1(3)-p2(3)) )  );
endfunction

function [y]=fconv(x, h) % fast convolve using fft/ifft (why isn't this a built-in function? it computes WAY faster? Like still have the other one but make this an option too...)
	Ly=length(x)+length(h)-1;
	Ly2=pow2(nextpow2(Ly));
	y=real(ifft(fft(x, Ly2).*fft(h,Ly2), Ly2));
	y=y(1:Ly);
	%y=y/max(abs(y));           % Normalize the output
endfunction
function [y]=fconvShort(x, h) % fast convolution but truncate to the original array size.  Not 100% sure it centers perfectly but worked fine for this
	Ly=length(x)+length(h)-1;
	Ly2=pow2(nextpow2(Ly));
	y=real(ifft(fft(x, Ly2).*fft(h,Ly2), Ly2));
	y=y(round(length(h)/2) : round(length(h)/2) + length(x)-1 );
	%y=y/max(abs(y));           % Normalize the output
endfunction

function [res] = fconv2(I,K) % fast (fft) 2D (image) convolution - I is image, K is kernel.  Returns an image the same size as I
[sizeX,sizeY]     = size(I);
[kernelX,kernelY] = size(K);
numRowsFft  = sizeX + kernelX;
numColsFft  = sizeY + kernelY;
startX = ceil((kernelX + 1) / 2);
startY = ceil((kernelY + 1) / 2);
res = ifft2(fft2(I, sizeX + kernelX, sizeY + kernelY) .* fft2(K, sizeX + kernelX, sizeY + kernelY));
res = abs(res(startX:startX + sizeX - 1, startY:startY + sizeY - 1));
end

function [f]=flipFFT(x) %an FFT of an image is sort of "inside out" from what we want, undo that
	sz = max(size(x));
	f = [x(floor(sz/2)+1:end) , x(1:floor(sz/2))];
end
function [f]=flipFFT2(x) %a 2D fft is sort of inside out from the image we want - undo that. 
	sx = size(x,1);
	sy = size(x,2);
	ix = floor(sx/2);
	iy = floor(sy/2);
	f = zeros(size(x));
	f(1:ix , 1:iy) = x(ix+1:end,iy+1:end);
	f(1:ix , iy+1:end) = x(ix+1:end,1:iy);
	f(ix+1:end , 1:iy) = x(1:ix,iy+1:end);
	f(ix+1:end , iy+1:end) = x(1:ix,1:iy);
end
function [f]=gpuFlipFFT2(x) %must pass this a gpuArray
	sx = size(x,1);
	sy = size(x,2);
	ix = floor(sx/2);
	iy = floor(sy/2);
	f = gpuArray(zeros(size(x)));
	f(1:ix , 1:iy) = x(ix+1:end,iy+1:end);
	f(1:ix , iy+1:end) = x(ix+1:end,1:iy);
	f(ix+1:end , 1:iy) = x(1:ix,iy+1:end);
	f(ix+1:end , iy+1:end) = x(1:ix,1:iy);
end

warning('off');
pkg load signal
pkg load ocl
warning('on');
nFrames = 90; %# of frames of animation to renter
runName = 'FFTTest47_conv_niceflow'; %name to give to this set of images / gif
folderName = strcat(runName,'/');

topPath = "C:/"; %where to create the output folder
if exist(strcat(topPath,folderName))
else
	mkdir(topPath,folderName);
end
doImageConv = true; % do we want to make a simulated acoustic image from the point spread function?
figure(1, 'position',[100,100,1200,500]);
subplot(1,2,1);
scriptPath = mfilename ("fullpathext");% find this script, and make a copy in the output folder for reference
copyfile(scriptPath,strcat(topPath,folderName,mfilename(),'.m'),'f');
arWidPlot =200; % size of the plot (in the output image) of the array.  Units are arbitrary. 
for frame = 1:nFrames
	fprintf('frame %d\n',frame);
	frameFactor = (frame-1)/(nFrames-1); %frameFactor is usually used to vary a parameter - it sweeps from 0 to 1 (inclusive) over the course of the animation
	plotLen =4500; % size of the overall plot (again units are arbitrary).  Must be much larger than the actual array to get good results.  This sets effectively the resolution of the simulation (high numbers = bigger computation, but higher fidelity). 
	sqr = zeros(plotLen,plotLen);% this will eventually hold the locations of each microphone.  It's an array of all 0's, but with 1's at the X-Y locations of each mic.  
	%This seems inefficient ... because it is, BUT taking the fft of this array will give us an approximate PSF for that array shape. 
	arWid = 100;%10+370*(frameFactor^1.8);%250-(225*(frameFactor^0.7));%20 + 200*(frameFactor^2); %size of the microphone array in those arbitrary units.  Commented things are from various different animations
	%to change what an animation does, I just edit this script directly and run it again, so there's a lot of commented out code from 
	%prior animations
	arCenter = plotLen/2;
	st = round(arCenter-arWid/2); %start and end are useful for knowing where the array is within sqr
	nd = round(arCenter+arWid/2);
	rng = nd-st;
	
	doGrid = false;%this switches some 'if's in a second, Grid makes a microphone array that's a rectangular grid, 
	doSpiral = true;% doSpiral makes a spiral with all microhpones populated
	doSparseSpiral = false;%sparse spiral makes the same spiral, but can vary the # of microphones populated
	doRandomFill = false;% is just ranomly placed microphones

	doWindow = true; %should we add a windowing function (/ "taper") to the array?  This helps suppress some artifacts but reduces sharpness. 
	%nMics = (0.8 * (nFrames-frame) + 0.2);
	micLocs = zeros(64,3);%x-y-z (z is unused) location of each microphone in space.
	if doGrid
		nX = round((frameFactor^2)  *120 + 4 );
		nY = round((frameFactor^2)*120 + 4);
		micLocs = zeros(nX*nY,3);
		for i = 0:(nX-1)
			for i2 = 0:(nY-1)
				micPos = round( ((i/(nX-1))-0.5) * rng + arCenter);%round( ((i/(nX-1))-0.5) * rng * (1-frameFactor*0.95) + arCenter);
				micPos2 = round( ((i2/(nY-1))-0.5) * rng + arCenter);
				%micPos =   round( ((i  /(nX-1))-0.5) * rng + ((floor(i  /5)*2-1)*frameFactor*30) + arCenter);
				%micPos2 = round( ((i2/(nY-1))-0.5) * rng + ((floor(i2/5)*2-1)*frameFactor*30) + arCenter);
				%sqr(micPos:micPos+1,micPos2:micPos2+1) = 1;
				sqr(micPos,micPos2) = 1;
				micLocs(i*nY + i2 + 1,:) = [micPos,micPos2,0];
			end
		end
	end
	if doSpiral
		%frameFactorA = mod(frameFactor,0.2);
		%frameFactorB = (frameFactor-frameFactorA);
		%frameFactorA = frameFactorA / 0.2;
		radius = arWid/2;% - ((arWid/2) * frameFactor);
		nArms = 9;%round(frameFactorB*5+2);
		armSpiralFactor = frameFactor*2*pi*nMicsPerArm / nArms;%(frameFactorA * 4 - 2) * (mod(nArms,2)*2-1);%(frame-1) / 15;
		nMicsPerArm = 9;
		r = 5;%frame;
		irad = (nMicsPerArm * r - radius) / (radius - r);
		micLocs = zeros(nArms*nMicsPerArm,3);
		for i = 1:(nArms*nMicsPerArm)
			iAlongArm = mod(i,nMicsPerArm)+1;
			iArm = floor(i/nMicsPerArm);
			%cplx = exp(((iAlongArm * armSpiralFactor / nMicsPerArm) + (iArm * 2 * 3.141 / nArms)) * j)      * (iAlongArm/nMicsPerArm) ^1 * radius;
			angle = ((iAlongArm * armSpiralFactor / nMicsPerArm) + (iArm * 2 * 3.141 / nArms));
			radial = (((iAlongArm+irad+1)/(nMicsPerArm+irad))^0.9 * radius);
			cplx = exp( angle * j) * radial;
			sqr(arCenter + round(real(cplx)) , arCenter + round(imag(cplx)) ) = 1;
			micLocs(i,1) = arCenter + round(real(cplx));
			micLocs(i,2) = arCenter + round(imag(cplx));
		end
	end
	if doSparseSpiral
		radius = arWid/2;
		armSpiralFactor = (frameFactor*2*pi*nMicsPerArm / (2*nArms));
		nArms = 13;
		nMicsPerArm = 17;
		r = 5;%2+ frameFactor*30; %internal radius, I think.  Forget why irad is calculated...
		nMics = 64;%round(nArms*nMicsPerArm*0.9);%180;%round(nArms*nMicsPerArm*(0.8 * (nFrames-frame)/nFrames + 0.2));
		micLocs = zeros(nMics,3);
		irad = (nMicsPerArm * r - radius) / (radius - r);
		if frame == 1
			permu = randperm(nArms*nMicsPerArm);
		end
		whichPop = permu(1:nMics); %allows nMics to change wout changing postns
		for i = 1:nMics %nArms*nMicsPerArm
			index = whichPop(i);
			iAlongArm = mod(index,nMicsPerArm)+1;
			iArm = floor(index/nMicsPerArm);
			%cplx = exp(((iAlongArm * armSpiralFactor / nMicsPerArm) + (iArm * 2 * 3.141 / nArms)) * j)      * (iAlongArm/nMicsPerArm) ^1 * radius;
			%cplx = exp(((iAlongArm * armSpiralFactor / nMicsPerArm) + (iArm * 2 * 3.141 / nArms)) * j)      * ((iAlongArm+irad+1)/(nMicsPerArm+irad))^(frameFactor*1.8) * radius;
			angle = ((iAlongArm * armSpiralFactor / nMicsPerArm) + (iArm * 2 * 3.141 / nArms));
			radial = ((iAlongArm+irad+1)/(nMicsPerArm+irad)) * radius;
			cplx = exp(angle * j) * radial;
			%cplx = real(cplx) + (imag(cplx)*j* sqrt(1-frameFactor));
			sqr(arCenter + round(real(cplx)) , arCenter + round(imag(cplx)) ) = 1;
			micLocs(i,1) = arCenter + round(real(cplx));
			micLocs(i,2) = arCenter + round(imag(cplx));
		end
	end
	if doRandomFill
		maxMics = 1000;
		if frame == 1
			staticMLocs = round(rand(maxMics,2)*rng + st);
		end
		nMics = min(max(round(frameFactor*maxMics),6),1000);
		micLocs = zeros(nMics,3);
		for i = 0:nMics-1
			%micPos = round( (rand()) * rng) + st;
			%micPos2 = round( (rand()) * rng) + st;
			%sqr(micPos:micPos+1,micPos2:micPos2+1) = 1;
			sqr(staticMLocs(i+1,1),staticMLocs(i+1,2)) = 1;
			micLocs(i + 1,:) = [staticMLocs(i+1,1),staticMLocs(i+1,2),0];
		end
	end
	if doWindow %lower the influence of microphones near the edges, reduces "grating lobes" 
		hamWd = round(arWid * 1.5);
		hw = hamming(hamWd);
		wind = hw*hw';
		hamSt = round(arCenter-(hamWd/2));
		hamNd = hamSt + hamWd-1;
		sqr(hamSt:hamNd , hamSt:hamNd) = sqr(hamSt:hamNd , hamSt:hamNd) .* wind;
	end
	%subplot(1,2,1);
	im = abs(flipFFT2(fft2(sqr)));%this is the real meat of this entire script - it generates the point spread fn.
#	colormap(jet);
#	imgSize = 600;
#	imagesc(im(arCenter-imgSize/2:arCenter+imgSize/2,arCenter-imgSize/2:arCenter+imgSize/2)');% , [0 208]);
#	subplot(1,2,2);
#	plot(micLocs(:,1),micLocs(:,2),'o');
#	axis([plotLen/2-(arWid/2+105), plotLen/2 + arWid/2+105, plotLen/2 - (arWid/2+105) , plotLen/2 + arWid/2+105]);
#	drawnow
#	outputFile = strcat(topPath , folderName,sprintf("Image%04d.png",frame));
#	saveas(1,outputFile,"png");
	imgSize = 1184;
	imrsz = im(arCenter-imgSize/2:arCenter+imgSize/2,arCenter-imgSize/2:arCenter+imgSize/2)';
	if doImageConv
		%subplot(2,2,1);
		%[ipic,map] = imread('randompcb03.png');
		%pic = ind2gray(ipic,map);
		ksize = 1800;%1184;
		kernel = im(arCenter-ksize/2:arCenter+ksize/2-1 ,  arCenter-ksize/2:arCenter+ksize/2-1 );
		%kernel = kim / max(max(kim));%im(arCenter-imgSize/2:arCenter+imgSize/2,arCenter-imgSize/2:arCenter+imgSize/2)';
		kernel = kernel - mean(mean(kernel));
		kernel = kernel / max(max(kernel));
		%kernel = kernel ;
		if frame == 1
			close all
			figure(1, 'position',[10,10,1000,1000]);
			picrgb = imread('randompcb03.png'); %this has a "simulation" of a perfect acoustic image - grayscale image of acoustic intensity.  I drew this one in paint, it works well enough for visualizing this.  You could make one of these an actual simulation to start with. 
			pic = cast(picrgb(:,:,1) , 'single') / 255;
			pic = pic - mean(mean(pic));
			%rns = rand(ksize)*0.02 - 0.01;
			%filt = filter2d(301,0.03);
		end
		spim = subplot(2,1,1);

		%kernel  = fconv2(kernel,filt);
		%warning('off');
		%krs = imresize(kernel,0.8,"linear");
		%warning('on');
		%kernel = kernel + krs;
		%bpic = conv2(kernel,pic);
		bpic = fconv2(pic,kernel);
		colormap(jet);
		%imagesc(bpic);
		warning('off');
		cm = ind2rgb(floor(bpic * 250 / max(max(bpic))) , jet(256)) * 255;
		warning('on');
		%dsize = size(cm,1:2) - size(pic);
		%imst = max(1,floor(dsize/2));
		%cmr = cm(imst(1):imst(1)+size(pic,1)-1 , imst(2):imst(2)+size(pic,2)-1 , :);
		if frame == 1
			oipic = imread('randompcb.png');
			%osz = size(oipic,2);
			%imscale(oipic,2)
		end
		factor = 0.35;
		avr = oipic * factor + cm*(1-factor);
		imshow(avr);
		set(spim,"position", [-0.12,0.48,0.95,0.35]);
		printf(" Show %d",frame);
		drawnow();
		pause(0.5);
		subplot(2,2,3);
	else
		subplot(1,2,1);
	end
	colormap(jet);
	%imgSize = 600;
	imagesc(imrsz);%im(arCenter-imgSize/2:arCenter+imgSize/2,arCenter-imgSize/2:arCenter+imgSize/2)');
	if doImageConv
		subplot(2,2,4);
	else
		subplot(1,2,2);
	end
	plot(micLocs(:,1),micLocs(:,2),'o');
	axis([plotLen/2-(arWidPlot/2), plotLen/2+arWidPlot/2, plotLen/2-(arWidPlot/2) , plotLen/2+arWidPlot/2]);
	drawnow();
	pause(0.5);
	outputFile = strcat(topPath , folderName,sprintf("Image%04d.png",frame));
	warning('off');
	h = gcf;
	saveas(h,outputFile,"png");
	warning('on');
end

printf("Done generating, converting to GIF\n");
%copyfile(scriptPath,strcat(topPath,folderName,mfilename(),'.m'),'f');
warning('off');
pkg load image; % Load the image package if not loaded
warning('on');
% Create a cell array of image filenames
%image_files = %cell(nFrames, 1);
path = strcat(topPath,folderName);%"C:/Users/john/Documents/PhasedAr_GPUCode/outputData/" , folderName);
%imwrite(imread(strcat(path,sprintf('Image%04d.png', 1)))  , strcat(path,'anim.gif') , 'gif' , 'DelayTime', 0.1 , 'Compression', 'lzw'  );
%imgs(:,:,:,1) = imread(strcat(path,sprintf('Image%04d.png', 1)));
clear imgs
for i = 1:nFrames
	%imwrite(imread(strcat(path,sprintf('Image%04d.png', i)))  , strcat(path,'anim.gif') , 'gif' , 'WriteMode', 'append','DelayTime', 0.1 , 'Compression', 'lzw'  );
	imgs(:,:,:,i) = imread(strcat(path,sprintf('Image%04d.png', i)));
	if mod(i,10) == 0
		printf(" %d ",i);
	end
end
printf("Saving\n");
imwrite(imgs , strcat(path,runName,'_anim.gif') , 'gif' , 'DelayTime', 0.2 , 'Compression', 'lzw');
printf("Done\n");
% Create the GIF
%imwrite(image_files, strcat(path,'anim.gif'), 'DelayTime', 0.1);
