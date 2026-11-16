%% Update plots

Pred_plot.ZData = reshape(V_pred, length(x_2), length(x_1));
sd_plot.ZData = reshape(sd, length(x_2), length(x_1));
EI_plot.ZData = reshape(EI, length(x_2), length(x_1));
Pred2D_plot.CData = reshape(V_pred, length(x_2), length(x_1));

Traj_plot.XData(end + 1) = X_e(end,1);
Traj_plot.YData(end + 1) = X_e(end,2);
Traj_act_plot.XData = X_e(end,1);
Traj_act_plot.YData = X_e(end,2);

loglikelihood_plot.XData(end + 1) = samples;
loglikelihood_plot.YData(end + 1) = loglikelihood(end);

pause(0.01)