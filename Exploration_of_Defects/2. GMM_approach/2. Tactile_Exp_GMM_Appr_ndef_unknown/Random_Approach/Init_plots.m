% Initialization of animated plots

fig1h = figure(1);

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

set(findall(fig1h,'-property','Interpreter'),'Interpreter','latex') 
set(findall(fig1h,'-property','TickLabelInterpreter'),...
    'TickLabelInterpreter','latex')
set(findall(fig1h, "-property", "FontSize"), "FontSize", 20)