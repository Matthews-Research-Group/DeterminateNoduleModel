%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This file contains supporting information of the following publication:
%
% Mechanistic modeling of the determinate nodule metabolism reveals enzymatic
% influences on improving nitrogen fixation efficiency
%
% by Rourou Ji, Joshua A.M. Kaste and Megan L. Matthews
%
% This MATLAB script allows to load kinetic model and perform the simulations.
%
% Author: rourouj2@illinois.edu
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear all;
rng(123);

% initial values and load parameter settings
[metabolite_names, reaction_names, x0, tspan, options] = Parameter_settings();
Vmax = Vmaxvalues();

Vmaxnew=Vmax;

% run ODE
[ T, X, FLUXss ] = nodrunSimulation(Vmaxnew,tspan,x0,options);

%compute slope
dt=100;
Tindex_total=length(T);
tpoints_end=Tindex_total;
tpoints_last100=Tindex_total-dt;

slope_last100=nodModel_ODE(T(tpoints_last100),X(tpoints_last100,:),Vmaxnew);
slopeend=nodModel_ODE(T(end),X(end,:),Vmaxnew);
slopechange_end=(slopeend-slope_last100)/100;

slopedata=cell(size(X,2),2);
slopedata(:,1)=metabolite_names;
slopedata(:,2)=num2cell(slopeend);

% steady state concentration and flux
Xss = X(end,:)'; 
FLUXss = FLUXss';
concdata = cell(length(Xss),2);
concdata(:,1) = metabolite_names;
concdata(:,2) = num2cell(Xss);
fluxdata = cell(length(FLUXss),2);
fluxdata(:,1) = reaction_names;
fluxdata(:,2) = num2cell(FLUXss);

%% Plots
figure();
plot(T,X);
xlabel('Time');
ylabel('Metabolite Concentration(mM)');
title('ODE Simulation Results');

%%
gCgN = gcgn(FLUXss);
params = kineticparams(Vmaxnew);
