% Execute the next lines in console to load the casadi object
% import casadi.*
% Erg_traj_ipopt = Function.load('/home/gustavo-fuentevilla/MATLAB/Ergodic_Tactile_Estimation_of_Defects_SIM2D/Casadi_Formulation_ExplTask/Erg_traj_ipopt.casadi');

close all
clearvars -except Erg_traj_ipopt
clc

import casadi.*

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

%% Defects definition

n_def = 3;

% We create non-Gaussian defects by mixing rectangle shaped ones
% One defect can be designed with more than one rectangle with different
% centroids, lengths and orientations.

% ----- First defect definition:
% Centroids
C_r_1 = [1.2, 1.2;
         1.19, 1.19];   
% Rotation angles
theta_r_1 = [135; 45];   
% Lengths (width, height)
rect_lens_1 = [0.05, 0.02;
               0.04, 0.01];     

def_1 = rectangular_def(Omega, C_r_1, theta_r_1, rect_lens_1);

% ----- Second defect definition:
C_r_2 = [1.4, 1.4];   
theta_r_2 = 135;   
rect_lens_2 = [0.1, 0.01];    
def_2 = rectangular_def(Omega, C_r_2, theta_r_2, rect_lens_2);

% ----- Third defect definition:
C_r_3 = [1.15, 1.4;
         1.15, 1.38]; 
theta_r_3 = [45, 0];   
rect_lens_3 = [0.025, 0.025;
               0.04, 0.01];    
def_3 = rectangular_def(Omega, C_r_3, theta_r_3, rect_lens_3);

% Geometric centers
def_centers = [def_1.Center; def_2.Center; def_3.Center];

% Real Probability Density Function (PDF)
pi_1 = 1;
pi_2 = 1;
pi_3 = 1;

Phi_x = pi_1*def_1.pdf + pi_2*def_2.pdf + pi_3*def_3.pdf;

% Visualize the defects definition (for debugging)
%
% fig1h = figure(1);
% tiledlayout(1,2)
% 
% nexttile
% surf(x_1_grid, x_2_grid, reshape(Phi_x, length(x_2), length(x_1)),...
%     "FaceColor","interp","EdgeColor","none")
% xlim([L_1_l, L_1_u])
% ylim([L_2_l, L_2_u])
% title("Real PDF")
% xlabel('$x_1$ [m]')
% ylabel('$x_2$ [m]')
% grid on
% 
% nexttile
% pcolor(x_1_grid, x_2_grid, reshape(Phi_x, length(x_2), length(x_1)),...
%     "FaceColor","interp","EdgeColor","none")
% hold on
% 
% plot(def_centers(:,1),def_centers(:,2), "r+",...
%      "MarkerSize",20, "LineWidth",5)
% hold off
% xlim([L_1_l, L_1_u])
% ylim([L_2_l, L_2_u])
% title("Real PDF")
% xlabel('$x_1$ [m]')
% ylabel('$x_2$ [m]')
% axis equal tight
% grid on
% colorbar
% 
% set(findall(fig1h,'-property','Interpreter'),'Interpreter','latex') 
% set(findall(fig1h,'-property','TickLabelInterpreter'), ...
%     'TickLabelInterpreter','latex')
% set(findall(fig1h, "-property", "FontSize"), "FontSize", 20)

%% Uniform PDF as an initial guess

Phi_hat_x_1 = unifpdf(x_1, L_1_l, L_1_u);
Phi_hat_x_2 = unifpdf(x_2, L_2_l, L_2_u);

[Phi_hat_x_1_grid, Phi_hat_x_2_grid] = meshgrid(Phi_hat_x_1, Phi_hat_x_2);
Phi_hat_x = prod([reshape(Phi_hat_x_1_grid,[],1),...
                 reshape(Phi_hat_x_2_grid,[],1)], 2);

%% Fourier coefficients for the first reference PDF

% Coefficients per dimension
K = 12;

% Index vectors set
k_1 = (0:K-1)';
k_2 = (0:K-1)';

[k_1_grid, k_2_grid] = meshgrid(k_1, k_2);

K_cal = [reshape(k_1_grid,1,[]); reshape(k_2_grid,1,[])];

% Parameters struct
Par_struct.K = K;
Par_struct.n = n;
Par_struct.K_cal = K_cal;
Par_struct.Omega = Omega;
Par_struct.dx_1 = dx_1;
Par_struct.dx_2 = dx_2;
Par_struct.L_i_l = L_i_l;
Par_struct.L_i_u = L_i_u;

[phi_k_reg, f_k_reg, h_k_reg] = FourierCoef_RefPDF(Phi_hat_x, Par_struct);

%% Initial conditions and parameters

N = 200;            % Number of samples for ergodic trajectory
t_f = 10;           % Time window per iteration
T_s = t_f/N;        % Sampling time
t = (0:T_s:t_f)';   % Time vector

% Initial states z = [z_1; z_2; z_3; z_4] = [x_1; x_1_dot; x_2; x_2_dot]
z_0 = [1; 0; 1; 0]; 

% Lambda pre-computation
p = 2;
Lambda_k = (1 + vecnorm(K_cal, p, 1)').^(-(n + 1)/2);

%% Spline interpolation on the trajectory

freq_spline = 200;
T_s_spline = 1/freq_spline;
t_spline = (0:T_s_spline:t_f)';

%% Loop for the Search task

% Maximum number of iterations
n_iter_max = 10;

% Registers
z_reg = zeros(N+1, 4, n_iter_max);
u_reg = zeros(N, 2, n_iter_max);
X_e_reg = zeros(N+1, 2, n_iter_max);
X_e_dot_reg = zeros(N+1, 2, n_iter_max);
phi_k_REG = zeros(K^n, 1, n_iter_max);
Phi_hat_x_reg = zeros(height(Omega), 1, n_iter_max + 1);
X_e_spline_reg = zeros(length(t_spline), 2, n_iter_max);
V_Xe_reg = zeros(length(t_spline), 1, n_iter_max);

% Initializations
z_act = z_0;
phi_k_act = phi_k_reg;
Phi_hat_x_act = Phi_hat_x;

% Measurement parameters
a = 5;      % Reference force
b = 10;     % Real PDF factor
c = 0.05;   % Noise factor
n_points = length(t_spline);

% Parameters for PDF Estimator
Par_PDF.Omega = Omega;
Par_PDF.dx_1 = dx_1;
Par_PDF.dx_2 = dx_2;
% Maximum possible defects to be found (used for cluster evaluation)
Par_PDF.D_max = 10; 

Par_PDF.Prev_Data = [];
Par_PDF.Prev_numComponents = [];

% Define the dimensions of the registers for the defects found with an
% initial value (these have to be removed at the end)
Par_PDF.Prev_Mu_found = [0, 0];
Par_PDF.Prev_Sigma_found = [0, 0; 0, 0];
Par_PDF.NoDataIterCounter = 0;

n_iter = n_iter_max;

% Threshold to find a defect
Par_PDF.Thres_Variation = sum(rect_lens_2,2)/2 + 0.12;
% Minimum axes lengths of gaussian ellipses 
% (additional optional constraint, not really used, setting to 0)
Par_PDF.MinAxisLengths = 0;
% Limit for One cluster
Par_PDF.OneClustDistLimit = 2*rect_lens_2(1,1) + 0.02;
Par_PDF.flag_ExplorationStage = true;

% Parameters definition for Variation constraint function

% Percentage of maximum constraint value to match with the first KL value
nu_p = 0.35;
% D_KL that matches the maximum constraint value (computed in estimator)
Par_PDF.D_KL_bar_u = [];
% Little offset under Threshold to find a defect, for numerical stability
Par_PDF.eps = 0.001;

% Maximum value for Constraint Computation
Par_PDF.MaxVarCons = nu_p*(L_1 + L_2) + (1 - nu_p)*...
                     (Par_PDF.Thres_Variation - Par_PDF.eps);

% Timers
T_ErgC_i = zeros(n_iter_max, 1);
T_PDF_i = zeros(n_iter_max, 1);

% Time for the whole Simulation
T_sim_tic = tic;

for i = 1:n_iter_max
    
    % Ergodic trajectory solver
    t_erg_init = tic;
    [Z, U] = Erg_traj_ipopt(z_act, phi_k_act);
    T_ErgC_i(i) = toc(t_erg_init);

    Z = full(Z)';
    U = full(U)';

    % Trajectory X_e(t) = [x_1, x_2]
    X_e = [Z(:, 1), Z(:, 3)];
    X_e_dot = [Z(:, 2), Z(:, 4)];

    % Spline interpolation
    x_1e_spline = spline(t, X_e(:,1), t_spline);
    x_2e_spline = spline(t, X_e(:,2), t_spline);
    X_e_spline = [x_1e_spline, x_2e_spline];

    % Evaluate PDF over trajectory
    def_1_V = rectangular_def(X_e_spline, C_r_1, theta_r_1, rect_lens_1);
    def_2_V = rectangular_def(X_e_spline, C_r_2, theta_r_2, rect_lens_2);
    def_3_V = rectangular_def(X_e_spline, C_r_3, theta_r_3, rect_lens_3);
    Phi_Xe = pi_1*def_1_V.pdf + pi_2*def_2_V.pdf + pi_3*def_3_V.pdf;

    % Measurements model along the trajectory
    Upsilon = a + b*Phi_Xe;
    delta = c*randn(n_points, 1);   % Gaussian Noise
    V_Xe = Upsilon + delta;         
    
    % Threshold to separate the most informative data
    Par_PDF.thres_meas = a + max(delta);

    % Registers
    z_reg(:,:,i) = Z;
    u_reg(:,:,i) = U;
    X_e_reg(:,:,i) = X_e;
    X_e_dot_reg(:,:,i) = X_e_dot;
    phi_k_REG(:,:,i) = phi_k_reg;
    Phi_hat_x_reg(:,:,i) = Phi_hat_x_act;
    X_e_spline_reg(:,:,i) = X_e_spline;
    V_Xe_reg(:,:,i) = V_Xe;

    % PDF Estimation
    Par_PDF.iteration = i;
    Par_PDF.Prev_Phi_hat_x = Phi_hat_x_act;

    t_pdf_init = tic;
    [Phi_hat_x_next, Estim_sol(i)] = PDF_Estimator(X_e_spline, V_Xe,...
                                                   Par_PDF);
    T_PDF_i(i) = toc(t_pdf_init);

    % Update Iterations Counter where No data have been found
    Par_PDF.NoDataIterCounter = Par_PDF.NoDataIterCounter +...
                                Estim_sol(i).flag_NoData;

    if Par_PDF.NoDataIterCounter == 2
        n_iter = i;
        break;
    end

    % Save D_KL from first iteration to build the constrain function
    if (i == 1) || (i == 2 && Par_PDF.NoDataIterCounter == 1)
        Par_PDF.D_KL_bar_u = Estim_sol(i).D_KL;
    end

    % Detect the falling edge of Exploration flag termination
    if i > 1
        falling_edge = (Estim_sol(i).flag_ExplorationStage - ...
                        Estim_sol(i-1).flag_ExplorationStage) == -1;
    else
        falling_edge = false;
    end
    % Save the Exploration flag (turned off) and the number of components 
    if falling_edge
        Par_PDF.flag_ExplorationStage = Estim_sol(i).flag_ExplorationStage;
        Par_PDF.Prev_numComponents = Estim_sol(i).numComponents;
    end

    % Save found defects if any
    Par_PDF.Prev_Mu_found = cat(1, Par_PDF.Prev_Mu_found,...
                                Estim_sol(i).Mu_found);
    Par_PDF.Prev_Sigma_found = cat(3, Par_PDF.Prev_Sigma_found,...
                                   Estim_sol(i).Sigma_found);

    % Save number of iterations achieved if we are done
    if Estim_sol(i).flag_done
        n_iter = i;
        break;
    end
    
    % Saving Data to use it as "Previous data" in next iterations
    Par_PDF.Prev_Data = Estim_sol(i).Data;

    % Compute new Fourier coefficients for \hat{Phi}(x)
    [phi_k_reg, ~, ~] = FourierCoef_RefPDF(Phi_hat_x_next, Par_struct);

    % Update parameters for next iteration
    z_act = Z(end,:)';                  % Initial condition for state
    phi_k_act = phi_k_reg;              % New target coefficients
    Phi_hat_x_act = Phi_hat_x_next;     % Next PDF

end

% Remove the initial value (zero values) for defects found 
Mu_found = Par_PDF.Prev_Mu_found(2:end, :);
Sigma_found = Par_PDF.Prev_Sigma_found(:,:,2:end);

T_sim_toc = toc(T_sim_tic);

%% Charts

Charts
