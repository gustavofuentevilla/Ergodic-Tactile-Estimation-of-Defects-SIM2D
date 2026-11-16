% Initialization of animated plots

fig1h = figure(1);
tiledlayout(3,3)

nexttile(1)
TrueF_plot = surf(x_1_grid, x_2_grid,...
    reshape(V_real, length(x_2), length(x_1)),...
    "EdgeColor", "none", "FaceColor", "interp");
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
title("Ground Truth Function to be Optimized")
xlabel('$x_1$ [m]')
ylabel('$x_2$ [m]')
grid on

nexttile(2)
Pred_plot = surf(x_1_grid, x_2_grid,...
    reshape(zeros(height(Omega),1), length(x_2), length(x_1)),...
    "EdgeColor", "none", "FaceColor", "interp");
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
title("GPR Prediction")
xlabel('$x_1$ [m]')
ylabel('$x_2$ [m]')
grid on

nexttile(3)
pcolor(x_1_grid, x_2_grid, reshape(Phi_x, length(x_2), length(x_1)),...
    "EdgeColor", "none", "FaceColor", "interp")
hold on
Traj_plot = plot(X_e(:,1), X_e(:,2),'k','LineWidth', 2,...
    'Marker','*', 'MarkerSize',8);
Traj_act_plot = plot(X_e(:,1), X_e(:,2),'red','LineWidth', 2,...
    'Marker','o', "MarkerFaceColor", "red", 'MarkerSize',8);
plot(X_e(1,1), X_e(1,2), 'rsq', 'LineWidth',4, 'MarkerSize',12)
hold off
axis equal
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
title("Evolution in Omega")

nexttile(4)
sd_plot = surf(x_1_grid, x_2_grid,...
    reshape(zeros(height(Omega),1), length(x_2), length(x_1)),...
    "EdgeColor", "none", "FaceColor", "interp");
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
title('Uncertainty')

nexttile(5)
EI_plot = surf(x_1_grid, x_2_grid,...
    reshape(zeros(height(Omega),1), length(x_2), length(x_1)),...
    "EdgeColor", "none", "FaceColor", "interp");
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
title('Expected Improvement'); 
grid on;

nexttile(6)
Pred2D_plot = pcolor(x_1_grid, x_2_grid,...
    reshape(zeros(height(Omega),1), length(x_2), length(x_1)),...
    "EdgeColor", "none", "FaceColor", "interp");
axis equal
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
title("Prediction")

nexttile(7, [1, 2])
loglikelihood = 0;
loglikelihood_plot = plot(0, loglikelihood, "LineWidth", 2);
title("Log-likelihood")
xlabel('Time [s]')
grid on

set(findall(fig1h,'-property','Interpreter'),'Interpreter','latex') 
set(findall(fig1h,'-property','TickLabelInterpreter'),...
    'TickLabelInterpreter','latex')
set(findall(fig1h, "-property", "FontSize"), "FontSize", 20)