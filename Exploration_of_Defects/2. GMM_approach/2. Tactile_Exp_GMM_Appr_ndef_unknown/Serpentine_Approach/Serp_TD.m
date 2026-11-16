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

%% Initial positions vector (points on the borders of Omega)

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

% interpolation
freq_interp = 200;
T_s_interp = 1/freq_interp;

% constant velocity
vel = 0.1;

%% Measurement parameters
a = 5;      % Reference force
b = 0.2;    % Real PDF factor
c = 0.05;   % Noise factor

% Initial position: 
% X_e is the vector to stack the serpentine samples
% X_e_sp is the vector to save all the interpolated trajectory
idx_X0 = 1;     % Change this index (1-20) to change the initial position
X_e = X0(idx_X0,:);

X_e_sp = X_e;

% Take the measurements
delta = c*randn(height(X_e_sp), 1);
V = a + b*pdf(gm_dist, X_e_sp) + delta;

% Execution time (during motion)
t_exec = 0;

%% Logic for detecting starting side of the domain

% Corners starting point detection
C_DownLeft = isequal(X_e, [L_1_l, L_2_l]);
C_DownRight = isequal(X_e, [L_1_u, L_2_l]);
C_TopRight = isequal(X_e, [L_1_u, L_2_u]);
C_TopLeft = isequal(X_e, [L_1_l, L_2_u]);

Corners = C_DownLeft || C_DownRight || C_TopRight || C_TopLeft;

% Sides starting point detection
Bottom = X_e(2) == L_2_l;
Right = X_e(1) == L_1_u;
Top = X_e(2) == L_2_u;
Left = X_e(1) == L_1_l;

if Corners
    d = 0;
elseif Bottom
    d = pdist2(X_e, [L_1_l, L_2_l]);
elseif Right
    d = pdist2(X_e, [L_1_u, L_2_l]);
elseif Top
    d = pdist2(X_e, [L_1_u, L_2_u]);
elseif Left
    d = pdist2(X_e, [L_1_l, L_2_u]);
end

%% Make sure to cover the entire work space given a target distance

% Maximum traveled distance (termination condition)
TravDist = 30;

% Compute the line spacing necessary to cover all the search space
h = L_1*L_2 / (TravDist + d - L_2);

% Assure the trajectory won't go outside the domain
h = h - 1e-6;

%% Animated plots

if animate
    Init_plots
end

%% Loop

% Initializations
flag_init = true;
timer_iter = [];
samples = 0;
Serp_TravDist = 0;

while Serp_TravDist <= TravDist

    samples = samples + 1;

    timer_init = tic;

    %% Logic for computing the next point in Omega

    % logic starting from the bottom
    if Bottom && ~C_DownRight
        if flag_init
            % First step: Displacement X+, Y remains
            X_e(end + 1,:) = [L_1_u, X_e(end,2)]; 
            flag_init = false;
        else
            % If the last 2 Y coordinates didn't change
            if X_e(end,2) == X_e(end-1,2)
                % Displacement upwards
                X_e(end + 1,:) = X_e(end,:) + [0, h]; 
            else
                % If they did, then check X coordinate to move
                if X_e(end,1) == L_1_l
                    % Displacement X+, Y remains
                    X_e(end + 1,:) = [L_1_u, X_e(end,2)]; 
                else
                    % Displacement X-, Y remains
                    X_e(end + 1,:) = [L_1_l, X_e(end,2)]; 
                end
            end
        end
        

    % logic starting from the right
    elseif Right && ~C_TopRight
        if flag_init
            % First step: Displacement Y+, X remains
            X_e(end + 1,:) = [X_e(end,1), L_2_u];
            flag_init = false;
        else
            % If last 2 X coordinates didn't change
            if X_e(end,1) == X_e(end-1,1)
                % Displacement to the left
                X_e(end + 1,:) = X_e(end,:) - [h, 0]; 
            else
                % If they did, then check Y coordinate to move
                if X_e(end,2) == L_2_l
                    % Displacement Y+, X remains
                    X_e(end + 1,:) = [X_e(end,1), L_2_u]; 
                else
                    % Displacement Y-, X remains
                    X_e(end + 1,:) = [X_e(end,1), L_2_l]; 
                end
            end
        end

    % logic starting from top
    elseif Top && ~C_TopLeft
        if flag_init
            % First step: Displacement X-, Y remains
            X_e(end + 1,:) = [L_1_l, X_e(end,2)]; 
            flag_init = false;
        else
            % If last 2 Y coordinates didn't change
            if X_e(end,2) == X_e(end-1,2)
                % Displacement downwards
                X_e(end + 1,:) = X_e(end,:) - [0, h]; 
            else
                % If they did, then check X coordinate to move
                if X_e(end,1) == L_1_l
                    % Displacement X+, Y remains
                    X_e(end + 1,:) = [L_1_u, X_e(end,2)]; 
                else
                    % Displacement X-, Y remains
                    X_e(end + 1,:) = [L_1_l, X_e(end,2)]; 
                end
            end
        end


    % logic starting from the left
    elseif Left && ~C_DownLeft
        if flag_init
            % First step: Displacement Y-, X remains
            X_e(end + 1,:) = [X_e(end,1), L_2_l];
            flag_init = false;
        else
            % If last 2 X coordinates didn't change
            if X_e(end,1) == X_e(end-1,1)
                % Displacement to the right
                X_e(end + 1,:) = X_e(end,:) + [h, 0]; 
            else
                % If they did, then check Y coordinate to move
                if X_e(end,2) == L_2_l
                    % Displacement Y+, X remains
                    X_e(end + 1,:) = [X_e(end,1), L_2_u]; 
                else
                    % Displacement Y-, X remains
                    X_e(end + 1,:) = [X_e(end,1), L_2_l]; 
                end
            end
        end



    end

    % Distance from last sample to current
    dist = pdist(X_e(end-1:end,:));

    % Estimated travel time with constant velocity
    t_traj = dist/vel;

    % Execution time vector
    t_exec = [t_exec; t_exec(end) + t_traj];

    % Make interpolation
    % t_interp = (t_exec(end-1):T_s_interp:t_exec(end)-T_s_interp)';
    t_interp = (t_exec(end-1):T_s_interp:t_exec(end))';
    x_e_sp = spline(t_exec(end-1:end), X_e(end-1:end,1), t_interp);
    y_e_sp = spline(t_exec(end-1:end), X_e(end-1:end,2), t_interp);
    X_e_sp_new = [x_e_sp, y_e_sp];
    X_e_sp(end+1:end+height(X_e_sp_new), :) = X_e_sp_new;
    
    % Update the measurements vector
    delta_new = c*randn(height(X_e_sp_new), 1);
    V_new = a + b*pdf(gm_dist, X_e_sp_new) + delta_new;
    delta = [delta; delta_new];
    V = [V; V_new];

    % Update the traveled distance after adding the new sample
    Serp_TravDist = Serp_TravDist + dist;

    timer_iter(end + 1, :) = toc(timer_init);

    if animate
        Update_plots
    end
    

end

%% Post-processing
% Here we post-process the information gathered during the search
% to estimate the defects

Par_PDF.thres_meas = a + max(delta);
Par_PDF.D_max = 10;
Par_PDF.OneClustDistLimit = 2*max(r_elips_Phi,[],"all") + 0.07;

Estim_sol = Postprocessing(X_e_sp, V, Par_PDF);

Priors_found = Estim_sol.Priors_found;
Mu_found = Estim_sol.Mu_found;
Sigma_found = Estim_sol.Sigma_found;

Charts
