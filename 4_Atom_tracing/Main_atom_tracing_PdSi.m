%% Atom Tracing
% load the reconstructed 3D volume
addpath('./src');
Recon_filename_part1 = '../3_Final_reconstruction_volume/PdSi_Volume/PdSi_Volume_part1.mat';
Recon_filename_part2 = '../3_Final_reconstruction_volume/PdSi_Volume/PdSi_Volume_part2.mat';
Recon_filename_part3 = '../3_Final_reconstruction_volume/PdSi_Volume/PdSi_Volume_part3.mat';
Recon_filename_part4 = '../3_Final_reconstruction_volume/PdSi_Volume/PdSi_Volume_part4.mat';

RecVol_part1 = importdata(Recon_filename_part1);
RecVol_part2 = importdata(Recon_filename_part2);
RecVol_part3 = importdata(Recon_filename_part3);
RecVol_part4 = importdata(Recon_filename_part4);
RecVol = cat(3,RecVol_part1,RecVol_part2,RecVol_part3,RecVol_part4);


% set Threshold
Th = 0;

% zero padd the reconstructed volume
Sdn_pad = My_paddzero(RecVol,size(RecVol)+20);

BoxSize0=3; %box size used for average when sorting peaks
BoxSize1=5; %box size used to find maxima
BoxSize2=7; %box size used box for fitting off-center gauss

[Xsize, Ysize, Zsize] = size(Sdn_pad);  

MaxNumberPeaks=1000000; %maximum number of peaks to find

% minimum distance constraint in the unit of pixel
Res = importdata('./Input/Res_PdSi.mat');
Dmin = 2.0 / Res; % this corresponds to 2 Angstrom for FePt reconstruction

DataMatrix = Sdn_pad;

[atom_pos, close_pos,  stats, statsI ] = find_possible_atoms(DataMatrix, Dmin, MaxNumberPeaks, BoxSize0, BoxSize1,BoxSize2,Th);

tight_support = My_obtain_tight_support_ver1(RecVol);

atom_pos(:,length(statsI.resnorm)+1:end) = [];

%%
NonAtomPercentage = 0.2;

bb = find(sum(atom_pos.^2,1)==0);

atom_pos(:,bb) = [];

[temp_model, ~] = My_Nonatom_Classification(DataMatrix,atom_pos,stats, tight_support, NonAtomPercentage,4,1,1);

cenpixels = repmat(round((size(DataMatrix)+1)/2)',[1, size(temp_model,2)]);
 ROTmodel = temp_model - cenpixels;

 Up = [1 0 0;
    0 1 0;
    0 0 1;];
 
ROTmodel = Up * [ROTmodel(1,:);ROTmodel(2,:);ROTmodel(3,:)];
ROTmodel = [ROTmodel(1,:);ROTmodel(2,:);ROTmodel(3,:)] + cenpixels;

ROTmodel = ROTmodel- cenpixels;
if ~isfolder('Output')
    mkdir('Output');
end
save('Output/PdSi_Tracing.mat','temp_model');