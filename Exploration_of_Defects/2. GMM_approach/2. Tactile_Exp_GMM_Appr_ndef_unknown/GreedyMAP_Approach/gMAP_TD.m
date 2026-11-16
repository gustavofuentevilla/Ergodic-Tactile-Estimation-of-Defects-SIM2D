close all
clear
clc

% Enable to see animated plots
animate = true;

%% Search space \Omega = [L_1_l, L_1_u] \times [L_2_l, L_2_u]

n = 2;

L_1_l = 1;
L_1_u = 1.5;

L_2_l = 1;
L_2_u = 1.5;

L_1 = (L_1_u - L_1_l);
L_2 = (L_2_u - L_2_l);

dx_1 = L_1/100;
dx_2 = L_2/100;

% Spatial dimensions \mathbf{x} = [x_1 x_2]^T
x_1 = (L_1_l:dx_1:L_1_u)';
x_2 = (L_2_l:dx_2:L_2_u)';

% Search space bounds (L_i_l = lower bounds, L_i_u = upper bounds)
L_i_l = [L_1_l, L_2_l];
L_i_u = [L_1_u, L_2_u];

[x_1_grid, x_2_grid] = meshgrid(x_1, x_2);

% Discretized search space
Omega = [reshape(x_1_grid,[],1), reshape(x_2_grid,[],1)]; 

%% Initial positions vector

X0 = [L_1_l, L_2_l;
      L_1_l + 1*L_1/5, L_2_l;
      L_1_l + 2*L_1/5, L_2_l;
      L_1_l + 3*L_1/5, L_2_l;
      L_1_l + 4*L_1/5, L_2_l;
      L_1_u, L_2_l;
      L_1_u, L_2_l + 1*L_2/5;
      L_1_u, L_2_l + 2*L_2/5;
      L_1_u, L_2_l + 3*L_2/5;
      L_1_u, L_2_l + 4*L_2/5;
      L_1_u, L_2_u;
      L_1_u - 1*L_1/5, L_2_u;
      L_1_u - 2*L_1/5, L_2_u;
      L_1_u - 3*L_1/5, L_2_u;
      L_1_u - 4*L_1/5, L_2_u;
      L_1_l, L_2_u;
      L_1_l, L_2_u - 1*L_2/5;
      L_1_l, L_2_u - 2*L_2/5;
      L_1_l, L_2_u - 3*L_2/5;
      L_1_l, L_2_u - 4*L_2/5];

%% Defects definition

n_def = 3;

% Defects generator
[Mu, Sigma, r_elips_Phi] = DefectsGen(n_def, L_i_l, L_i_u);

% Same severities
%
gm_dist = gmdistribution(Mu, Sigma);

% For different severities
%
% proportions = [1/(1+2+3),...
%                2/(1+2+3),...
%                3/(1+2+3)];
% gm_dist = gmdistribution(Mu, Sigma, proportions);

% Real Probability Density Function (PDF)
Phi_x = pdf(gm_dist, Omega);

%% Parameters

% constant velocity
vel = 0.1;

%% Measurement parameters
a = 5;      % Reference force
b = 0.2;    % Real PDF factor
c = 0.05;   % Noise factor

% Real measurement (without noise)
V_real = a + b*Phi_x;

% Initial position
idx_X0 = 1;     % Change this index (1-20) to change the initial position
X_e = X0(idx_X0,:);

% Take the measurements
delta = c*randn(height(X_e), 1);
V = a + b*pdf(gm_dist, X_e) + delta;

% Execution time (during motion)
t_exec = 0;

%% Animated plots

if animate
    Init_plots
end

%% Loop

% Initializations
TravDist = 30;
timer_iter = [];
samples = 0;
gMAP_TravDist = 0;

while gMAP_TravDist <= TravDist

    samples = samples + 1;

    timer_init = tic;

    % Fit the GPR model using (Position-Measurement) data
    mdl = fitrgp(X_e, V,...
                'KernelFunction', 'squaredexponential',...
                'Standardize',true,...
                'SigmaLowerBound',0.1,...
                'BasisFunction','constant',...
                'PredictMethod','exact');

    % Predict the objective (measurements) over the search space
    [V_pred, sd] = predict(mdl, Omega);

    % Sort V_pred (the first element is the maximum)
    [Vp_sorted, idx_Vp] = sort(V_pred, 1, "descend");

    % Re-arrange Omega accordingly
    OmegaSortedVP = Omega(idx_Vp,:);

    % Algorithm for selecting the next sample X
    for j = 1:height(Vp_sorted)
        % Save the maximum
        Vp_max = Vp_sorted(j);
        % Check for equal V_pred maximum values
        idxEqVp = Vp_max == Vp_sorted;
        % Extract the set of possible X's in which V_pred is maximum
        posibleX = OmegaSortedVP(idxEqVp, :);
        % Select a random X from the set
        idx_rand = randi(height(posibleX));
        x_next = posibleX(idx_rand, :);
        % check for already visited point, if already visited, iterate
        % again
        flag_visitedP = ismember(x_next, X_e, "rows");
        if ~flag_visitedP
            break;
        end
    end
    
    % Add the next sample
    X_e(end + 1,:) = x_next;

    % Distance from last sample to current
    dist = pdist(X_e(end-1:end,:));

    % Estimated travel time with constant velocity
    t_traj = dist/vel;

    % Execution time vector
    t_exec = [t_exec; t_exec(end) + t_traj];

    % Update the measurement vector
    delta_new = c*randn(height(x_next), 1);
    V_new = a + b*pdf(gm_dist, x_next) + delta_new;
    delta = [delta; delta_new];
    V = [V; V_new];

    % Update the log-likelihood
    loglikelihood = [loglikelihood;...
                     mdl.LogLikelihood];

    % Update the traveled distance after adding the new sample
    gMAP_TravDist = gMAP_TravDist + dist;

    % Save times in a vector
    timer_iter(end + 1, :) = toc(timer_init);

    disp("Traveled distance: " + gMAP_TravDist + " <= " + TravDist)
    
    if animate
        Update_plots
    end

end

%% Post-processing
% Here we post-process the information gathered during the search
% to estimate the defects

Par_PDF.thres_meas = a + max(delta);
Par_PDF.D_max = 10;
Par_PDF.Thres_Variation = max(sum(r_elips_Phi));
Par_PDF.OneClustDistLimit = 2*max(r_elips_Phi,[],"all") + 0.07;

Estim_sol = Postprocessing(X_e, V, Par_PDF);

Priors_found = Estim_sol.Priors_found;
Mu_found = Estim_sol.Mu_found;
Sigma_found = Estim_sol.Sigma_found;

Charts
