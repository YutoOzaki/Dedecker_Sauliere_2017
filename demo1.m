function demo1()
    %% 
    T_x = readtable("Yuto_Ozaki_Japanese_Traditional_Omori-Jinku_20220701_song_f0.csv");
    T_y = readtable("Yuto_Ozaki_Japanese_Traditional_Omori-Jinku_20220701_desc_f0.csv");
    
    figure(1);
    subplot(3, 1, 1); scatter(T_x.time, T_x.voice_1, 10); ylim([60, 300]);
    subplot(3, 1, 2); scatter(T_y.time, T_y.voice_1, 10); ylim([60, 300]);
    subplot(3, 1, 3); 
    scatter(T_x.time, T_x.voice_1, 10); hold on
    scatter(T_y.time, T_y.voice_1, 10); hold off
    ylim([60, 300]);

    %%
    X = T_x.voice_1;
    X(X == 0) = NaN;
    Y = T_y.voice_1;
    Y(Y == 0) = NaN;
    
    [U, V, gam_hat_x, gam_hat_y] = ustat_ds(X, Y);

    %%
    figure(2);
    plot(gam_hat_x); hold on
    plot(gam_hat_y); hold off

    %%
    [A, tau, ~] = pb_effectsize(X(~isnan(X)), Y(~isnan(Y)));

    %% Comparison
    fprintf('Relative effects: %3.5f, %3.5f\n', 1 - U, A);
    fprintf('Error variance: %3.5f, %3.5f\n', V, (sum(~isnan(X)) + sum(~isnan(Y)))*tau^2);
end