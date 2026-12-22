% Lorenzo Lombardi, Guido Germano 2025-2026

% Main code for the calibration of a Heston model
% This main script calls other core functions that allow
% The calibration of a Heston model with a single or double
% volatility component.

% The code is organized in 4 steps:
% Data loading
% Data processing
% Model calibration
% Plotting of the results

clc
warning('off', 'all') 
clearvars
close all

addpath('Function', 'Data');

%% Load Data

% ----- Common name for both txt and workspace -----
baseName = 'test';

% ----- Start recording Command Window output -----
diary([baseName '.txt']);   % Save all Command Window output
disp(baseName)
month = 'Dec';
day   = '01';
plot_load = 0;

run('LoadMarketData');

%% Data Processing
% Select starting maturities (tau)
% TauStart = 2; %tau = 1/52
% TauStart = 3; %tau =2/52
% TauStart = 4; %tau =3/52
%TauStart = 5; %tau =1/12
% TauStart = 6; %tau =2/12
% TauStart = 7; %tau =3/12
TauStart = 8; %tau =4/12

% Select ending maturities (tau)
TauEnd = 17; % tau > 5y 
% TauEnd = 18; % tau > 6y
% TauEnd = 19; % tau > 7y
%TauEnd = 20; % tau > 10y
%TauEnd = 21; % tau > 15y
%TauEnd = 24; % tau > 30y

plot_dataprep = 1;
run("DataProcess.m")

%% Calibration 

% Model setup for multi-Heston 
N = 1; % Number of volatility process Heston model N = 1 Heston; N = 2 Double Heston

% Calibration mode
price_cal = 1; % 1 to calibrate on prices, 0 to calibrate only on implied volatility
vol_cal   = 0; % 0 to calibrate only on prices, 1 to calibrate on implied volatility

% Constraints
Price_constr = 0; % Price constraints active (1), inactive (0)
Vol_constr   = 0; % Volatility constraints active (1), inactive (0)

% Other
save_iter_info = 1; % Save information at each iteration (1 to enable)

% Tolerance
%%% ---  Price optimization options ---
Price_Algorithm         = 'sqp';  % Optimization Algorithm 
Price_ConstraintTol     = 1e-7;   % Constraint tolerance
Price_MaxFunEvals       = 20000;  % Maximum function evaluations
Price_OptimalityTol     = 1e-6;   % Optimality tolerance for 
Price_StepTol           = 1e-8;   % Step tolerance
Price_MaxIterations     = 1000;    % Max iterations
Price_ObjectiveLimit    = 1e-6;   % ObjectiveLimit

%%% ---  Volatility optimization options ---
Vol_Algorithm           = 'sqp';    % Optimization Algorithm 
Vol_ConstraintTol       = 1e-7;     % Constraint tolerance
Vol_MaxFunEvals         = 20000;    % Maximum function evaluations
Vol_OptimalityTol       = 1e-6;     % Optimality tolerance for 
Vol_StepTol             = 1e-8;     % Step tolerance
Vol_MaxIterations       = 1000;      % Max iterations
Vol_ObjectiveLimit      = 1e-6;     % ObjectiveLimit

% Use Parallel Computing Toolbox
useParallel = true;

% Auto-check for Parallel Computing Toolbox
if useParallel && isempty(ver('parallel'))
    fprintf('Warning: Parallel Computing Toolbox required but not found. Switching to SERIAL mode.\n');
    useParallel = false;
end

run('Calibrator.m')

%% - Results and Plots
reprint_results = 0;
surface_plot = 1;
surface_error_plot = 0;
smile_plot = 0;
iter_plot = 0;
ATM_plot = 1;

run('Plots.m')

% end
diary off;   % Stop recording Command Window output
save([baseName '.mat']);   % Save ALL workspace variables