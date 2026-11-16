%% Update plots

Traj_plot.XData(end + 1) = X_e(end,1);
Traj_plot.YData(end + 1) = X_e(end,2);
Traj_act_plot.XData = X_e(end,1);
Traj_act_plot.YData = X_e(end,2);

pause(0.01)