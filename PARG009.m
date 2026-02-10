PI = 3.141592653589793238462643383279502;
TWOPI = PI*2;
PIo2 = PI/2;
TORAD = PI / 180;
TODEG = 180 / PI;
j = sqrt(-1);
pkg load signal
pkg load ocl

printf("Starting\n");

if exist("cmag") != 0 % Script has to be run once to declare some functions on the first pass - I can't seem to get octave to declare functions before use - this skips all the imaging code and just declares some utility fns


	nFrames = 1
	loopingFrames = false;
	for frame = 1:nFrames

		arraySpacing = 1; % array is on a 1 inch grid
		C = 1125 * 12; % inches per second

		%nMy = 8;
		%nMx = 12;
		%nM = 64;
		nMics = 96; %nMy * nMx;
		doRecreateArray = 1;
		if doRecreateArray || (exist("micLocs")==0)
			micLocs = zeros(nMics,3);
			doRecreateArray = 1;
		end

		if doRecreateArray % different functions for making array shapes
			doGrid = 1;
			doSpiral = 0;
			doSparseSpiral = 0;
			doGridSpiral = 0;
			doGridCircle = false;
			if doGrid
				arraySpacing = 1.05^frame;
				xunev = 0;%.25;
				yunev = 0;%1.25;
				nMx = 12;
				nMy = 8;
				for xi = 1:nMx
					for yi = 0:nMy-1
						micLocs(xi+yi*nMx,1) = (xi - ((nMx+1)/2))*arraySpacing;
						micLocs(xi+yi*nMx,2) = (yi+1 - ((nMy+1)/2))*arraySpacing;

						if xi <= 4
							micLocs(xi+yi*nMx,1) -= xunev;
							if yi <= 3
								micLocs(xi+yi*nMx,2) -= yunev;%3.5;
							else
								micLocs(xi+yi*nMx,2) += yunev;%/3.5;
							end
						elseif xi <= 8  %center panels
							if yi <= 3
								micLocs(xi+yi*nMx,2) -= yunev;
							else
								micLocs(xi+yi*nMx,2) += yunev;
							end
						else
							micLocs(xi+yi*nMx,1) += xunev;
							if yi <= 3
								micLocs(xi+yi*nMx,2) -= yunev;%/3.5;
							else
								micLocs(xi+yi*nMx,2) += yunev;%/3.5;
							end
						end

						%if yi <= 4
						%	micLocs(xi,yi,2) -= yunev;
						%else
						%	micLocs(xi,yi,2) += yunev;
						%end

						micLocs(xi+yi*nMx,3) = 0;
					end
				end
			end

			if doSpiral
				radius = 1.5;
				armSpiralFactor = 1.5;
				nArms = 8;
				nMicsPerArm = 8;%floor(nMics / nArms);
				if nMicsPerArm * nArms != nMics
					printf("nArms * nperarm != nMics\n");
					return
				end
				for i = 1:nMics
					iAlongArm = mod(i,nArms)+1;
					iArm = floor(i/nArms);
					cplx = exp(((iAlongArm * armSpiralFactor / nMicsPerArm) + (iArm * 2 * 3.141 / nArms)) * j)      * (iAlongArm/nMicsPerArm) ^1 * radius;
					micLocs(i,1) = real(cplx);%xi nMx
					micLocs(i,2) = imag(cplx);%yi  nMy
				end
			end
			if doSparseSpiral
				radius = 1.055^frame;
				radius
				armSpiralFactor = 1.5;%1.02^(frame-1);
				nArms = 13;
				nMicsPerArm = 14;%floor(nMics / nArms);
				r = 0.25;
				irad = (nMicsPerArm * r - radius) / (radius - r);
				%(irad + 1) / (nMicsPerArm+irad)*radius;
				%if nMicsPerArm * nArms != nMics
				%	printf("nArms * nperarm != nMics\n");
				%	return
				%end
				if frame == 1
					whichPop = randperm(nArms*nMicsPerArm,nMics);
				end
				for i = 1:nMics
					iAlongArm = mod(whichPop(i),nArms);
					iArm = floor(whichPop(i) / nArms);
					cplx = exp(((iAlongArm * armSpiralFactor / nMicsPerArm) + (iArm * 2 * 3.141 / nArms)) * j)      * ((iAlongArm+irad+1)/(nMicsPerArm+irad)) * radius;
					micLocs(i,1) = real(cplx);%xi nMx
					micLocs(i,2) = imag(cplx);%yi  nMy
				end
			end
			if doGridSpiral
				radius = 4;%3.2;
				startRot = 40 * PI / 180;
				% I have 6, 4x4 panels, what can I do with these?
				i = 1;
				for pno = 0:5
					theta = pno * 2 * PI / 6 + mod(pno,2)*0.2 ; %rotation for determining the position of center
					rot = exp(theta * j);
					rad = radius + mod(pno,2) * radius * 1.03^frame ;
					cplxp = rot * rad;
					panelx = real(cplxp);
					panely = imag(cplxp);
					panelz = 0;
					panelrot = theta + startRot + mod(pno,2)*0.5*PI/4 + pno*frame/1500 ;%+ (pno / 10);
					panelz = rand();
					panelx += rand();
					panely += rand();
					for mnox = 0:3
						for mnoy = 0:3
							x = mnox-1.5;
							y = mnoy - 1.5;
							z = mod(pno,2)*0;
							%cplx = x + (y*j); % moved to last step to allow out-of-plane rotation
							%cplx = cplx * exp(panelrot * j);
							%x = real(cplx);
							%y = imag(cplx);

							index = (pno * 16) + (mnox * 4) + mnoy;
							yi = floor(index/12)+1;
							xi = mod(index,12)+1;

							panelVect = [x y z];
							panelVect *= rotz(-45);
							panelVect *= roty(10+pno-frame/10);
							panelVect *= rotz(45);
							panelVect *= rotz(-panelrot * 180 / PI);

							micLocs(i,1) = panelVect(1) + panelx;
							micLocs(i,2) = panelVect(2) + panely;
							micLocs(i,3) = panelVect(3) + panelz;% + sqrt((x+panelx)^2 + (y+panely)^2) / 20;
							i++;
						end
					end
				end
			end
			if doGridCircle
				radius = 5;%3.2;
				startRot = 30 * PI / 180;
				% I have 6, 4x4 panels, what can I do with these?
				for pno = 0:5
					theta = pno * 2 * PI / 6; %rotation for determining the position of center
					rot = exp(theta * j);
					rad = radius;
					cplxp = rot * rad;
					panelx = real(cplxp);
					panely = imag(cplxp);
					panelz = 0;
					panelrot = theta + startRot + rand();%+ (pno / 10);
					%panelz = rand();
					panelx += rand()/2;
					panely += rand()/2;
					for mnox = 0:3
						for mnoy = 0:3
							x = mnox-1.5;
							y = mnoy - 1.5;
							z = mod(pno,2)*0;
							%cplx = x + (y*j); % moved to last step to allow out-of-plane rotation
							%cplx = cplx * exp(panelrot * j);
							%x = real(cplx);
							%y = imag(cplx);

							index = (pno * 16) + (mnox * 4) + mnoy;
							yi = floor(index/12)+1;
							xi = mod(index,12)+1;

							panelVect = [x y z];
							panelVect *= rotz(-45);
							panelVect *= roty(0);
							panelVect *= rotz(45);
							panelVect *= rotz(-panelrot * 180 / PI);

							micLocs(xi,yi,1) = panelVect(1) + panelx;
							micLocs(xi,yi,2) = panelVect(2) + panely;
							micLocs(xi,yi,3) = panelVect(3) + panelz;% + sqrt((x+panelx)^2 + (y+panely)^2) / 20;
						end
					end
				end
			end
			showArOnly = 0;
			if showArOnly
				xs = micLocs(:,1);
				ys = micLocs(:,2);
				zs = micLocs(:,3);
				%plot3(xs,ys,zs,'o');
				plot(xs,ys,'o');
				axis ([-15, 15, -15, 15], "square");
				return;
			end
		end

		restart = false;

		%prevMicHash = 0;

		txBarker = false;
		simulateFreeSpace = true;%restart;%false;%true;
		simulateSimpleBarker = false;
		loadRealData = false;
		simulate3D = false;
		rxOnly = false;%true;
		rxFft = true;
		convertToPdm =false;
		rxBarker = false ;
		txPerpCode = false;
		recomputeImagingArray = true; % TODO, clean up recompute array vs restart
		addRandomNoise = true;
		randomNoisePower = 1e-7;
		doDeconv = false;
		doComputePSF = false; %run script once with this true, then do doDeconv and it will deconvolve images
		makeVideo = true;
		freqsOfInterest = [6000,7000, 8000, 9000];
		nFreqOfI = size(freqsOfInterest,2);

		if doComputePSF
			restart = true;
		end
		if doDeconv
			pkg load image;
		end

		micDataIsInGPU = false;
		micDataIsInCPU = false;
		useCpuOnly = false;


		micHash = 32;
		for i = 1:nMics
				micHash = mod(floor(micHash * 1233 * (321028102 + floor(micLocs(i,1)*100) + i * 50)) +57 ,     42328998425);
				micHash = mod(floor(micHash * 1356 * (3215102 + floor(micLocs(i,2)*101) + i * 51)) + 63 ,         43328998427);
				micHash = mod(floor(micHash * 3147 * (331148107 + floor(micLocs(i,3)*103) + i * 37+mod(i,7))) + 20 , 43438995423);
		end
		printf("Array hash = %d\n",micHash);
		if (exist("prevMicHash","var")==0)
			prevMicHash = 0;
			printf("Mic position hash does not exist - creating\n");
			restart = true;
			recomputeImagingArray = true;
		end
		if(prevMicHash == micHash)
			recomputeImagingArray = false;
			printf("------NOT recomputing image phase arrays!-------\n");
		else
			restart = true;
			recomputeImagingArray = true;
			printf("Do recompute phase arrays\n");
		end
		%prevMicHash = micHash;

		if restart
			printf("Recreating mic data arrays\n");
			nReadings = 150000;
			micData = zeros(nMics,nReadings,'single');
			micDataAnalog = zeros(size(micData),'single');
			sampleRate = 1000000;
			sampleTimes = (1:nReadings)/sampleRate;
		end

		if (simulateFreeSpace || doComputePSF) && restart
			nEmit = nFreqOfI;
			emitterData = zeros(nEmit,nReadings); % time-domain data for what it's transmitting
			emitterLocs = zeros(nEmit,3); % xyz position of each
			if txBarker % we're transmitting barker-coded pulses from each emitter

			elseif rxOnly
				printf("Creating micDataAnalog...");
				for ei=1:nEmit
					emitterData(ei,:) = rand(size(sampleTimes))-0.5;%cos(sampleTimes * freqsOfInterest(ei) * TWOPI); % 4KHz source
					if doComputePSF
						emitterLocs(ei,:) = [0 , 0 , 700];  %location in inches from array center
					else
						emitterLocs(ei,:) = [50,50,700];%[-121+div4 , 61 , 400];  %location in inches from array center
					end
					for i = 1:nMics
							ofst = dist3d(emitterLocs(ei,:) ,  micLocs(i,:));
							dSamples = round((ofst/C) * sampleRate);
							micDataAnalog(i,dSamples+1:end) =  micDataAnalog(i,dSamples+1:end)  + (emitterData(ei,1:(nReadings-dSamples))) / (ofst*ofst);
					end
				end
				printf("Done\n");
			end
		end

		if simulate3D

			%%%%%%%%%%%%% SETUP AND MESHING %%%%%%%%%%%

			simTime = 0.05;
			#micData = zeros(nMx,nMy,nReadings,'single');
			#micDataAnalog = zeros(size(micData),'single');
			sampleRate = 1000000;
			nReadings = sampleRate * simTime;
			nsamp = nReadings;
			sampleTimes = (1:nReadings)/sampleRate;

			% X/Y/Z are different between the array and simulation space, sim space generally Z=0 is "flat ground", (so up is +z,
			%array is at x=0 and spans +- Y and Z, with Y in 3D space being X in the array space, and Z in 3D space being Y in the array).
			%The things we're imaging are generally in positive X direction.
			micArrayX = 4;
			micArrayY = 4;
			micArrayPos = [0,7,0];
			micSpacing = 1;

			nRx = 9; % number of receivers
			nTx = 9; % number of transmitters
			txen = [1 ,0,0];
			txToRxDel = ocl_zeros(nRx,nTx);
			txToRxPwr = ocl_zeros(nRx,nTx);

			txLocs = ocl_zeros(nTx,3); % 3D location of each txmitter
			txNorm = ocl_zeros(nTx,3); % normal vector of each txmitter
			rxLocs = ocl_zeros(nRx,3); % same for RXs
			rxNorm = ocl_zeros(nRx,3);
			txSize = ocl_ones(nTx,1);
			rxSize = ocl_ones(nRx,1);

			txSize(9) = 5;
			rxSize(9) = 5;

			txLocs(1,2) = 5;
			txLocs(2,2) = 3;
			txLocs(3,2) = 2;
			txLocs(4,2) = 0;
			txLocs(5,1) = 4;
			txLocs(5,2) = 4;
			txLocs(6,1) = 4;
			txLocs(6,2) = 3;
			txLocs(7,1) = 4;
			txLocs(7,2) = 4;
			txLocs(8,1) = 4;
			txLocs(8,2) = 3;
			txLocs(9,1) = 7;
			txLocs(9,2) = 2.5;

			txNorm(1:4,1) = 1;
			txNorm(7:8,1) = 1;
			txNorm(5:6,1) = -1;
			txNorm(9,1) = -1;
			txLocs = txLocs';
			txNorm = txNorm';

			%defines which rx's will copy their data to which tx's for txmission/reflection.  Rx is index 1, Tx is 2, fraction is 3
			rxTxPairs = [5,5,0.5 ; 7,7,0.5 ;
						  5,7,0.5 ; 7,5,0.5 ;
						  6,8,0.5 ; 8,6,0.5 ;
						  6,6,0.5 ; 8,8,0.5 ;
						  9,9,1];
			rxLocs = txLocs;
			rxNorm = txNorm;
			nRx = nTx;

			micArraySize = micArrayX * micArrayY;
			micRxLocs = ocl_zeros(micArraySize,3);
			micRxNorms = ocl_zeros(micArraySize,3);
			micRxNorms(1:micArraySize,1) = ocl_ones(micArraySize,1);
			for x = 1:micArrayX
				for y = 1:micArrayY
					micRxLocs(x+y*micArrayX,2) = micArrayPos(2) + ( ((x-1)-((micArrayX-1)/2)) * micSpacing);
					micRxLocs(x+y*micArrayX,3) = micArrayPos(3) + ( ((y-1)-((micArrayY-1)/2)) * micSpacing);
				end
			end

			nRx += micArraySize;
			%TODO, any pure Rx DOESN'T need to iterate until the last one!

			%first run binary space partition, check which tx/rx planes are facing each other.  Does not account for occlusion.
			drs = ocl_zeros(nRx);
			onSide = ocl_int8(zeros(nRx,nTx));
			for r = 1:nRx
				drs(r) = -(rxLocs(:,r)' * rxNorm(:,r));
			end
			for t = 1:nTx
				dt = -(txLocs(:,t)' * txNorm(:,t));
				for r = 1:nRx
					if t != r % an rx should never hear it's own tx
						onSide(r,t) = ocl_int8(gather(txNorm(:,t)' * rxLocs(:,r) + dt > 0));
						onSide(r,t) *= ocl_int8(gather(rxNorm(:,r)' * txLocs(:,t) + drs(r) > 0));
					end
				end
			end

			%onSide is now an array of 1's and 0's that tells us if we should bother checking power and distance

			txToRxPwr = ocl_zeros(nTx,nRx);
			txToRxDel = ocl_zeros(nTx,nRx);
			cpuOnSide = gather(onSide);
			for t = 1:nTx
				for r = 1:nRx
					if cpuOnSide(r,t)
						dx = sqrt(sum((txLocs(:,t)-rxLocs(:,r)) .* (txLocs(:,t)-rxLocs(:,r))));
						txToRxDel(t,r) = round(dx*sampleRate/C);
						txToRxPwr(t,r) = atan(gather(rxSize(r)) / gather(dx)) / (PIo2); % todo: occlusion
					end
				end
			end

			rxToTx = ocl_zeros(nTx,nRx);
			for i = 1:size(rxTxPairs,1) % this is easier, just go through rxTxPairs to associate Tx's and Rx's, no fancy 3D math.  Nice.
				rxToTx(rxTxPairs(i,1),rxTxPairs(i,2)) = rxTxPairs(i,3);
			end

			cpuTxLocs = gather(txLocs);
			cpuRxLocs = gather(rxLocs);
			cpuTxNorm = gather(txNorm);
			cpuRxNorm = gather(rxNorm);
			close all;
			quiver(cpuTxLocs(1,:),cpuTxLocs(2,:),cpuTxNorm(1,:),cpuTxNorm(2,:),0.2);
			hold on;
			quiver(cpuTxLocs(1,:),cpuTxLocs(2,:),cpuTxNorm(2,:).*gather(txSize)',cpuTxNorm(1,:).*gather(txSize)',1,'.');
			quiver(cpuTxLocs(1,:),cpuTxLocs(2,:),cpuTxNorm(2,:).*-gather(txSize)',cpuTxNorm(1,:).*-gather(txSize)',1,'.');

			#pause();

		#	txToRxPwr = gpuArray( [
		#		0 , 0.25 , 0 , 0 ;
		#		0.25 , 0 , 0 , 0 ;
		#		0 , 0 , 0 , 0.5 ;
		#		0 , 0 , 0.3 , 0 ]);
		#	txToRxDel = gpuArray(
		#	                      [ 0 , 4 , 0 , 0 ;
		#	                        4 , 0 , 0 , 0 ;
		#	                        0 , 0 , 0 , 3 ;
		#	                        0 , 0 , 3 , 0]);
		#	rxToTx = gpuArray([
		#	               0 , 0  ,  0 , 0 ;
		#	               0 ,0.5,0.5,0 ;
		#	               0 ,0.5,0.5,0 ;    %ocl_zeros(nTx,nRx);
		#	               0 , 0 , 0 , 1]);

		%%%%%%%%%%%%% SOLVER %%%%%%%%%%%%%%%%%%%%

			rxData = ocl_zeros(nsamp,nRx);
			txData = ocl_zeros(nsamp,nTx);
			origTxData = txData;
			origTxData(1,1) = 1;


		% this is the actual solver, just iteratively plays out another round of tx, then rx, clearing each array every time
			for i = 1:100
				rxData = ocl_zeros(nsamp,nRx);
				for t = 1:nTx
					for r = 1:nRx
						if gather(txToRxPwr(t,r)) > 0.000001
							ofst = gather(txToRxDel(t,r));
							rxData((ofst+1):end , r) += txData(1:(end-ofst) , t) * txToRxPwr(t,r);
						end
					end
				end
				txData = origTxData; % keeps the "original" (non-reflection or transmission) sources only
				for r = 1:nRx
					for t = 1:nTx
						if(gather(rxToTx(t,r)) > 0.000001)
							txData(1:end,t) += rxData(1:end,r)*rxToTx(t,r);
						end
					end
				end
			end

			if txBarker

			else

			end

		end %end 3D simulation

		if convertToPdm && restart
			if useCpuOnly
				printf("Converting to PDM (CPU) ...\n");
				for xi = 1:nMics
					printf("\t\tMic (%d) st ... ",i);
					qe = 0; % quantization error
					dY = 1 / (2^24);
					for n = 1:nReadings
						qe += micDataAnalog(i,n) / 1024;
						s = sign(qe);
						qe -= s*dY;
						micData(i,n) = s;
					end
					printf("Done\n");
				end
			else
				printf("Converting to PDM (GPU) ... ");
				gpuMicData = gpuArray(micData);
				gpuMicAnalog = gpuArray(micDataAnalog) * (2^14);
				qe = gpuArray(zeros(nMics,'single'));
				for n = 1:nReadings
					qe += gpuMicAnalog(:,n);
					s = sign(qe);
					qe -= s;
					gpuMicData(:,n) = s;
				end

				micData = gather(gpuMicData(:,70001:end));
				micDataAnalog = micDataAnalog(:,70001:end);
				gpuMicData = gpuMicData(:,70001:end);
				gpuMicAnalog = gpuMicAnalog(:,70001:end);
				nReadings -= 70000;
				sampleTimes = (1:nReadings)/sampleRate;

				micDataIsInGPU  = true;
				micDataIsInCPU = false;
				printf(" Done\n");
				%micData = gather(gpuMicData);
			end
		elseif restart
			printf("Trimming micData ...");
			micData = micDataAnalog(:,70001:end);
			micDataAnalog = micData;%micDataAnalog(:,:,40001:end);
			gpuMicData =gpuArray(micData);% gpuMicAnalog(:,:,40001:end);
			gpuMicAnalog = gpuMicData;%gpuMicAnalog(:,:,40001:end);
			nReadings -= 70000;
			sampleTimes = (1:nReadings)/sampleRate;

			micDataIsInGPU  = true;
			micDataIsInCPU = true;
			printf("Done\n");
		end

		if loadRealData
			folder = 'G:\My Drive\College\Capstone\Partialbackup\';
			filename = 'Barker_15k_11x1_headOn_close';
			extension = '.log';
			%ld = load('-ascii',folder+logFile);
			if exist([folder,filename,'.mat']) == 2
				fprintf("Found data as mat, loading...");
				load([folder,filename,'.mat']);
				fprintf("Done\n");
			else
				micOrderLut = zeros(1,96);
				for i=1:12
					for j=1:8
						micOrderLut((i-1)*8+j) = (i*8)-(j-1);
					end
				end

				%s = dir([folder,filename]);
				%fileSizeBytes = s.bytes;
				%fileSizeLines = fileSizeBytes / bytesPerLine;

				fid = fopen([folder,filename,extension], 'r');
				%[x, count] = fscanf(fid, '%s\r\n',Inf);
				lineIndex = 1;
				fprintf("Scanning forward in file ... ");
				while ~feof(fid) %&& lineIndex < startAtReading
					line = fgetl(fid);
					if line(1) == ':'
						break; %lineIndex = lineIndex + 1;
					end
				end
				fprintf("Done\n");

				numReadings = 0;
				if(line(2) == 't')
					startingTime = sscanf(line(4:12),'%X');
				else
					startingTime =  -1;
				end
				prevLength = -1;
				prevTimeStamp = -1;
				lineIndex = 1; %index into data array
				fileLinePrealloc = 150000;
				fileLines = single(zeros(96,fileLinePrealloc));
				if feof(fid)
					fprintf("Failed! reached EOF without hitting start of packet");
				else
					fprintf("Reading file...\n");
					while ~feof(fid)
						line = fgetl(fid);
						if line(1) == ':'
							headerData = sscanf(line(4:12),'%X');
							switch (line(2))
							case 't'
								%if (prevTimeStamp ~= -1 && prevLength ~= -1)
								%	if(headerData ~= (prevLength/rdgsPerPack) + prevTimeStamp && headerData ~= 0)
								%		lastError = sprintf("Dropped %d packets @ %d", (headerData -((prevLength/rdgsPerPack) + prevTimeStamp)),headerData);
								%	end
								%end
								prevTimeStamp = headerData;
								%if (mod(headerData,3) == 0)
								printf("Read to line %d\n",lineIndex);
								%end
							case 'l'
								if numReadings+headerData >= fileLinePrealloc
									numReadings = fileLinePrealloc;
									fileLines(1,numReadings) = single(1);
								else
									numReadings = numReadings + headerData;
									prevLength = headerData;
									fileLines(1,numReadings) = single(1); %expands array at least every packet instead of every line
								end
							case 'v'
							case 'e'
								if headerData ~= 0
									lastError = sprintf("Log error!: %X",headerData);
								end
							otherwise
								%fprintf("load %s : %f %% done\n",fileString,fix(100*lineIndex / fileSizeLines));
							end
						else
							micInts(1) = hex2dec(line(1:8  ));%sscanf(line(1:8  ),'%x');
							micInts(2) = hex2dec(line(9:16  ));%sscanf(line(9:16 ),'%x');
							micInts(3) = hex2dec(line(17:24  ));%sscanf(line(17:24),'%x');
							for i = 1:32
								fileLines(micOrderLut(i   ),lineIndex) = single(bitget(micInts(1),33-i)*2-1);
								fileLines(micOrderLut(i+32),lineIndex) = single(bitget(micInts(2),33-i)*2-1);
								fileLines(micOrderLut(i+64),lineIndex) = single(bitget(micInts(3),33-i)*2-1);
							end
							if lineIndex == fileLinePrealloc
								break; %out of ~feof while loop
							end
							if mod(lineIndex,1000) == 1
								fprintf("%d ",lineIndex);
							end
							lineIndex = lineIndex + 1;
						end
					end
				end
				fprintf("Done!\n");
				fclose(fid);
				fprintf("Saving...");
				save([folder,filename,'.mat'],'fileLines');
				fprintf("Done\nReading - size is %d\n",lineIndex);
			end
		end

		if addRandomNoise == true && doComputePSF == false && restart == true
			rnp = randomNoisePower * 2;
			printf("Adding noise...");
			for i = 1:nMics
					micData(i,:) += (rand(1,nReadings)-0.5) * rnp;
			end
			gpuMicData =gpuArray(micData); %TODO, this will break PDM
			micDataAnalog = micData;
			gpuMicAnalog = gpuMicData;
			printf("Done\n");
		else
			micData = micDataAnalog;
			gpuMicData =gpuArray(micData);
		end
		if rxOnly
			printf("Starting image processing\n");
			imgXRes = 256;
			imgYRes = 256;
			imgYFOV = 120;
			imgXFOV = 120;
			doRecompResnFOV = false;
			if makeVideo && loopingFrames
				nFIter = 1;
			elseif makeVideo
				nFIter = 1:5;
			else
				nFIter = 1:size(freqsOfInterest,2);
				subImages = zeros(imgXRes,imgYRes,size(freqsOfInterest,2));
			end
			for fi = nFIter
				if makeVideo && loopingFrames
					freqOfInt = 12000;
				elseif makeVideo
					freqOfInt = 8000 + fi*500;
				else
					freqOfInt = freqsOfInterest(fi);
				end
				%extract phase of each mic for this frequency
				cosFilter = single(cos(sampleTimes * freqOfInt * TWOPI));
				sinFilter = single(sin(sampleTimes * freqOfInt * TWOPI));
				gpuCosFilter = gpuArray(cosFilter); % generates the I & Q signals to be multiplied by the mic data
				gpuSinFilter = gpuArray(sinFilter);
				%gpuMicCosCor = reshape( reshape( gpuMicData , [nMx*nMy , nReadings]) * gpuCosFilter' , [nMx,nMy]);%* permute(gpuMicData, [3 2 1]) , [nMx,nMy]);
				gpuMicCosCor = (gpuMicData * gpuCosFilter')' ;
				%gpuMicSinCor = reshape( reshape( gpuMicData , [nMx*nMy , nReadings]) * gpuSinFilter' , [nMx,nMy]); % reshaping is annoying but gets fast multiplication & sum
				gpuMicSinCor =  (gpuMicData  * gpuSinFilter')';
				%move the phase array back to CPU
				%if useCpuOnly
				micCosCor = gather(gpuMicCosCor);
				micSinCor = gather(gpuMicSinCor);
				%end

				for i = 1:nMics
					ampl = 0.1 + cmag(micCosCor(i),micSinCor(i));
					if useCpuOnly
						micCosCor(i) = micCosCor(i) / ampl;
						micSinCor(i) = micSinCor(i) / ampl;
					end
					gpuMicCosCor(i) /= ampl;
					gpuMicSinCor(i) /= ampl;
				end

				printf("Image gen at %d\n",freqOfInt);

				if useCpuOnly
					imageOutput = zeros(imgXRes,imgYRes);
					for xp = 1:imgXRes
						printf(" %d ",xp);
						for yp = 1:imgYRes
							thetax = (xp / imgXRes) * imgXFOV - (imgXFOV/2);
							thetay = (yp / imgYRes) * imgYFOV - (imgYFOV/2);
							thetax = thetax * PI / 180.0;
							thetay = thetay * PI / 180.0;
							si1x = -2*PI*sin(thetax) / C;
							si1y = 2*PI*sin(thetay) / C;
							si2x = si1x * freqOfInt;
							si2y = si1y * freqOfInt;
							sumr = 0;
							sumi = 0;
							for i = 1:nMics %this might be broken for real 3D...
								six = micLocs(i,1) * si2x;
								siy = micLocs(i,2) * si2y;
								re = cos(six+siy); %real and imag parts of phase delay vector
								im = sin(six+siy);
								mre = micCosCor(i);
								mim = micSinCor(i);
								sumr = sumr + (mre*re) - (mim*im);
								sumi = sumi + (mre*im) + (mim*re);
							end
							imageOutput(xp,yp) = magSq(sumr,sumi);
						end
					end
					printf("\n");
				else  % if using GPU
					if (fi == 1) && (recomputeImagingArray == true) && doRecompResnFOV
						printf("Correction Array ... ");
						si2ArX = zeros(imgXRes,imgYRes); % converts from image pixel to phase per microphone
						si2ArY = zeros(imgXRes,imgYRes);
						si2ArZ = zeros(imgXRes,imgYRes);
						for xp = 1:imgXRes
							#printf(" %d ",xp);
							for yp = 1:imgYRes
								thetax = (xp / imgXRes) * imgXFOV - (imgXFOV/2);
								thetay = (yp / imgYRes) * imgYFOV - (imgYFOV/2);
								thetax = thetax * PI / 180.0;
								thetay = thetay * PI / 180.0;
								theta = sqrt(thetax^2 + thetay^2);
								si1x = -2*PI*sin(thetax) / C; % this ends up as the ratio of x/y/(z?) position to time difference
								si1y = 2*PI*sin(thetay) / C;
								si1z = 2*PI*cos(theta) / C;
								si2ArX(xp,yp) = si1x; %                                    todo, optomize this!!! this whole section should be REALLY EASY to do in parallel!
								si2ArY(xp,yp) = si1y;
								si2ArZ(xp,yp) = si1z;
							end
						end
						gpuSi2ArX = gpuArray(reshape(si2ArX,[],1));
						gpuSi2ArY = gpuArray(reshape(si2ArY,[],1));
						gpuSi2ArZ = gpuArray(reshape(si2ArZ,[],1));
						%gpuMicLocs = gpuArray(micLocs);
					else
						printf("Skipping cor array gen ");
					end
					gpuMicLocs = gpuArray(micLocs);
					%if (exist("gpuSi2ArXnF","var") == 0) || ((recomputeImagingArray == true) && (fi == 1))
					%	gpuSi2ArXnF = gpuArray(reshape(si2ArX,[],1));% * freqOfInt;
					%	gpuSi2ArYnF = gpuArray(reshape(si2ArY,[],1)) ; % this is the time delay (*2*pi) per distance in x/y/z, so multiply by freq and position to get time delay
					%	gpuSi2ArZnF = gpuArray(reshape(si2ArZ,[],1)); % for a particular pixel direction
					%end
					%gpuSi2ArX = gpuSi2ArXnF * freqOfInt;
					%gpuSi2ArY = gpuSi2ArYnF * freqOfInt;
					%gpuSi2ArZ = gpuSi2ArZnF * freqOfInt;
					%printf("Done\nGPU ar reshape ... ");
					%we're dealing with 2D of image + 2D input data, move each to 1D to simplify matrix ops
					%gpuImageOutput = gpuArray(reshape(imageOutput,1,[]));
					%gpuSi2ArX = gpuArray(reshape(si2ArX,[],1));
					%gpuSi2ArY = gpuArray(reshape(si2ArY,[],1));
					%gpuSi2ArZ = gpuArray(reshape(si2ArZ,[],1));

					%gpuMicCosCor = reshape(gpuMicCosCor,1,[]); %check - should be unnecessary now! we've FINALLY moved to 1D mic loc array
					%gpuMicSinCor = reshape(gpuMicSinCor ,1,[]);
					%gpuMicLocs = gpuArray(reshape(micLocs,[],3));
					%gpuMicLocs = gpuArray(micLocs);
					printf("Done\nPre-math ... ");
					six = gpuMicLocs(:,1) * gpuSi2ArX' * freqOfInt; % this converts our mic x(/y/z) position to a phase offset
					siy = gpuMicLocs(:,2) * gpuSi2ArY' * freqOfInt;
					siz = gpuMicLocs(:,3) * gpuSi2ArZ' * freqOfInt;
					re  = ocl_single(cos(six + siy + siz));
					im = ocl_single(sin(six + siy + siz));
					printf("Done\n");
					randPerm = 0;
					if randPerm
						printf("Rand perm ... ");
						micsidx = 1:nMics;
						%mics1 = micsidx(randperm(length(micsidx)));
						%mics2 = mics1(48+1:end);
						%mics1 = mics1(1:48);
						mic1 = micsidx(1:3:end);
						mic2 = micsidx(2:3:end);
						mic3 = micsidx(3:3:end);

						mics1 = [mic1,mic2];
						mics2 = [mic2,mic3];
						cre = gather(re);
						cim = gather(im);
						cmcc = gather(gpuMicCosCor);
						cmsc = gather(gpuMicSinCor);

						gmcc1 = gpuArray(cmcc(mics1));
						gmcc2 = gpuArray(cmcc(mics2));
						gmsc1 = gpuArray(cmsc(mics1));
						gmsc2 = gpuArray(cmsc(mics2));
						re1 = gpuArray(cre(mics1,:));
						im1 = gpuArray(cim(mics1,:));
						re2 = gpuArray(cre(mics2,:));
						im2 = gpuArray(cim(mics2,:));
						printf("Done\n actual image gen ... ");
						%everything up to now was just prep - these three lines really do all the processing
						sumr1 = (gmcc1 * re1)  -  (gmsc1 * im1);
						sumi1 = (gmcc1 * im1) + (gmsc1 * re1);
						gpuImageOutput1 = sqrt(sumr1.*sumr1 + sumi1.*sumi1);

						%well, now these 6 since we're doing it twice, but whatevs
						sumr2 = (gmcc2 * re2) - (gmsc2 * im2);
						sumi2 = (gmcc2 * im2) + (gmsc2 * re2);
						gpuImageOutput2 = sqrt(sumr2.*sumr2 + sumi2.*sumi2);

						%make two images from a random subset of microphones, then multiply those images together for (hopefully) massive contrast
						%I have not optimized this at all from an image stability/quality perspective.   Or processing, really.
						gpuImageOutput = sqrt(gpuImageOutput1 .* gpuImageOutput2);
						printf("Done\n");
					else
						printf("Image gen ... ");
						sumr = (gpuMicCosCor * re) - (gpuMicSinCor * im); % complex multiplication of the phase vector with each microphone vector
						sumi = (gpuMicCosCor * im) + (gpuMicSinCor * re);
						gpuImageOutput = sqrt(sumr.*sumr + sumi.*sumi);
						printf("Done\n");
					end
					printf("Cleanup and gather ... ");
					%micLocs = reshape(micLocs,nMx,nMy,3);
					%gpuMicCosCor = reshape(gpuMicCosCor,nMx,[]);
					%gpuMicSinCor = reshape(gpuMicSinCor,nMx,[]);
					gpuImageOutput = reshape(gpuImageOutput,imgXRes,[]);
					imageOutput = abs(gather(gpuImageOutput));
					printf("Done\n");
				end

				#colormap(jet);
				#imagesc(imageOutput);
				if doDeconv && doComputePSF == false
					imageOutput = deconvwnr(imageOutput,psfs(:,:,fi)); % is it really THIS easy?.  No.  No it is not...
				end
				if makeVideo
					%imagesc(imageOutput');
					mx = max(max(imageOutput));
					if loopingFrames == true
						outputFile = strcat("C:/Users/john/Documents/PhasedAr_GPUCode/outputData/" , "gridSpiralVsSpiral/",sprintf("Image%04d.bmp",frame));
					else
						outputFile = strcat("C:/Users/john/Documents/PhasedAr_GPUCode/outputData/" , "firstTest/",sprintf("Image%04d.bmp",fi));
					end
					imwrite( ind2rgb(gray2ind(imageOutput' / mx) , jet) , outputFile);
				else
					subImages(:,:,fi) = imageOutput;
					subplot(2,3,fi);
					colormap(jet);
					imagesc(imageOutput');
					title(sprintf('F=%d',freqOfInt));
				end
			end
			if makeVideo == false
				subplot(2,3,6);
				plot(micLocs(:,1),micLocs(:,2),'o','color','k');

				multImage = sqrt(sqrt( subImages(:,:,1) .* subImages(:,:,2) .* subImages(:,:,3) .* subImages(:,:,4) ));
				subplot(2,3,5);
				imagesc(multImage');
			end
			%title(sprintf("dX=%d  dY=%d spac=%d",xunev,yunev,arraySpacing));
			%subplot(2,3,5);
			%plot(subImages(:,120,3));
			%subplot(2,3,6);
			%plot(micLocs(:,:,1),micLocs(:,:,2),'o','color','k');
			%title(sprintf("dX=%d  dY=%d spac=%d",xunev,yunev,arraySpacing));
			%axes('title',sprintf("dX=%d  dY=%d",xunev,yunev));
			if doComputePSF
				printf("Saving PSF's\n");
				psfs = subImages;
			end
		end

		if rxFft
			micDataFt = fft(micData')';

		end
		%Fq is frequency of carrier, Fs is sample rate
		%cPC is oscillations per segment of the code
		%num is the barker code size (only certain numbers allowed!)
		if rxBarker
			barkerFreq = 15000; % frequency
			barkerFs = 1000000; %sample rate
			barkerN = 1; % num of oscillations per symbol
			barkerNum = 11; % # of symbols, only 2,3,4,5,7,11,13 alloweed
			bark = single(Barker(barkerFreq,barkerFs,barkerN,barkerNum));
			bconv = zeros(size(fileLines));%96,size(fileLines,2)+size(bark,2)-1);
			fprintf("Convolving with bark...");
			for i = 1:nMics
				bconv(i,:) = fconvShort(fileLines(i,:),bark);
			end
			fprintf("Done\n");
			%for x
		end

		if txPerpCode
		end

		printf("Done\n");
		prevMicHash = micHash;

	end % end big outside for loop
else % if fns not declared yet
	printf("Declaring functions (run script again to do imaging)...\n");
	function bark = Barker(Fq,Fs,cPC,num)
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
	function [y]=fconvShort(x, h)
		Ly=length(x)+length(h)-1;
		Ly2=pow2(nextpow2(Ly));
		y=real(ifft(fft(x, Ly2).*fft(h,Ly2), Ly2));
		y=y(round(length(h)/2) : round(length(h)/2) + length(x)-1 );
		%y=y/max(abs(y));           % Normalize the output
	endfunction
end
