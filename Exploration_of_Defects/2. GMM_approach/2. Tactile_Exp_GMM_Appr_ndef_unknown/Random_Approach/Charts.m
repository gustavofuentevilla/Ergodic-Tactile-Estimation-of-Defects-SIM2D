%% Plot results

fig10h = figure(10);
tiledlayout(4,4)

nexttile(1, [1, 4])
plot(t_exec, X_e, "LineWidth", 3)
xlabel('Time [s]')
ylabel('Position [m]')
title("Position")
legend("$x_{e_1}$", "$x_{e_2}$")

nexttile(5, [1, 4])
plot(t_exec, V, "LineWidth", 3)
xlabel('Time [s]')
ylabel('Force [N]')
title("Measurements")
legend("$V(t)$")

nexttile(9, [2,2])
pcolor(x_1_grid, x_2_grid, reshape(Phi_x, length(x_2), length(x_1)),...
    "EdgeColor", "none", "FaceColor", "interp")
colorbar
hold on
plot(X_e(:,1), X_e(:,2), "k-*", "LineWidth", 3, "MarkerSize", 8)
plot(X_e(1,1), X_e(1,2), 'rsq', 'LineWidth',4, 'MarkerSize',12)
plot(X_e(end,1), X_e(end,2), "o", "MarkerFaceColor", "r", "MarkerSize", 12)
hold off
legend({"Real PDF", "Trajectory", "Initial position", "Final position"},...
       "Location", 'northeastoutside')
axis equal tight
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xlabel("$x_1$")
ylabel("$x_2$")
title("Exploration trajectory")

% Plots: Results of estimation %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

FoundDef_color = hex2rgb("#238b45");
NotFoundDef_color = "yellow";
RealDef_color = "black";
Trayectory_color = hex2rgb("#d94801");

% -------- Preprocessing
GMM_hat = gmdistribution(Mu_found, Sigma_found);
if GMM_hat.NumComponents > 0
    Phi_hat_final = pdf(GMM_hat, Omega);
else
    Phi_hat_final = zeros(height(Omega), 1);
end
n_def_found = size(Sigma_found, 3);

nbDrawingSeg = 100;
tmp_vec = linspace(-pi, pi, nbDrawingSeg)';
Elipse_Phi = zeros(height(tmp_vec), 2, n_def);
for j = 1:n_def
    Elipse_Phi(:,:,j) = [cos(tmp_vec), sin(tmp_vec)] * ...
        real(3*sqrtm(Sigma(:,:,j))) + ...
        repmat(Mu(j,:),nbDrawingSeg,1);
end

if ~isempty(Sigma_found)
stdev_Phi_hat = zeros(size(Sigma_found));
Sigma_ast_Phi_hat = zeros(size(Sigma_found));
Elipse_Phi_hat = zeros(height(tmp_vec), 2, n_def_found);
for j = 1:n_def_found
    stdev_Phi_hat(:,:,j) = sqrtm(Sigma_found(:,:,j));
    Sigma_ast_Phi_hat(:,:,j) = 3*stdev_Phi_hat(:,:,j);
    Elipse_Phi_hat(:,:,j) = [cos(tmp_vec), sin(tmp_vec)]* ...
        real(Sigma_ast_Phi_hat(:,:,j)) +...
        repmat(Mu_found(j,:), nbDrawingSeg, 1);
end
end

% ------- Plotting
nexttile(11, [2,2])

title("Result",'Interpreter','latex')
xlabel("$x_1$ [m]")
ylabel("$x_2$ [m]")
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
xtickformat('%.1f')
ytickformat('%.1f')
axis square
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
hold on

% For equal level of severities on the defects
%
for j = 1:n_def
    realdef_ax = plot(Elipse_Phi(:,1,j), Elipse_Phi(:,2,j),...
        "-.", "LineWidth", 3,...
        "Color", RealDef_color);
end
plot(Mu(:,1),Mu(:,2),'.','MarkerSize',15, "Color", RealDef_color)

% For different level of severities on the defects
%
% for j = 1:n_def
%     realdef_ax = plot(Elipse_Phi(:,1,j), Elipse_Phi(:,2,j),...
%                         "-.", "LineWidth", 15*proportions(j),...
%                         "Color", RealDef_color);
%     plot(Mu(j,1),Mu(j,2),'.','MarkerSize',60*proportions(j),...
%         "Color", RealDef_color)
% end    


% Real defects ellipses plotting

% For equal level of severities
%
for j = 1:n_def
    R_def_ax = plot(Elipse_Phi(:,1,j), Elipse_Phi(:,2,j), "-.",...
        "LineWidth", 3, "Color", RealDef_color);
end
plot(Mu(:,1),Mu(:,2),'.','MarkerSize',15,"Color",RealDef_color)

% For different level of severities
%
% for j = 1:n_def
%     R_def_ax = plot(Elipse_Phi(:,1,j), Elipse_Phi(:,2,j),...
%                         "-.", "LineWidth", 15*proportions(j),...
%                         "Color", RealDef_color);
%     plot(Mu(j,1),Mu(j,2),'.','MarkerSize',60*proportions(j),...
%         "Color", RealDef_color)
% end 

% Plot estimated centers
%
if ~isempty(Mu_found)
plot(Mu_found(:,1), Mu_found(:,2), '+', ...
    'LineWidth', 3, 'color', FoundDef_color);
end
hold off

% Plot found defects
if n_def_found >= 1
    for j = 1:n_def_found
        F_def_ax = patch(Elipse_Phi_hat(:,1,j), Elipse_Phi_hat(:,2,j), ...
            FoundDef_color,...
            'LineWidth', 3, 'EdgeColor', FoundDef_color, "FaceAlpha",0.2);
    end
end

legend([R_def_ax, F_def_ax], {"Real defects", "Estimation"},...
       "Location", 'northeastoutside')

set(findall(fig10h,'-property','Interpreter'),'Interpreter','latex') 
set(findall(fig10h,'-property','TickLabelInterpreter'),'TickLabelInterpreter','latex')
set(findall(fig10h, "-property", "FontSize"), "FontSize", 20)



% colormap(brewermap(15,"-Blues"))

