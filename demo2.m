function demo2
    %%
    n = 750;
    m = 500;
    mu = 1.2;
    sgmsq_1 = 4;
    sgmsq_2 = 1;
    Z = zeros(n, 1);
    
    %%
    J = 4096;
    U = zeros(J, 2);
    V = zeros(J, 1);
    tau = zeros(J, 1);
    dof = zeros(J, 1);

    for j=1:J
        Z(1) = rand();
        for i=2:n
            Z(i) = 0.5*(Z(i - 1) + 1*(rand() > 0.5));
        end
        X = norminv(Z, mu, sqrt(sgmsq_1));
    
        Y = normrnd(mu, sqrt(sgmsq_2), [m, 1]);
    
        [U(j, 1), V(j)] = ustat_ds(X, Y);
        [U(j, 2), tau(j), dof(j)] = pb_effectsize(Y, X);
    end
    
    p = normcdf(U(:, 1), 0.5, sqrt(V(:, 1))/sqrt(n));
    p_bbk = normcdf(U(:, 2), 0.5, tau);

    %%
    figure(1);
    subplot(4, 1, 1); histogram(U(:, 1));
    subplot(4, 1, 2); 
        histogram(sqrt(V)/sqrt(n), 'EdgeColor', 'none'); hold on
        histogram(tau, 'EdgeColor', 'none'); hold off
    subplot(4, 1, 3);
        plot(sort(p)); xlim([1, J]), ylim([0, 1]); hold on
        plot([1, J], [0, 1]); hold off
    subplot(4, 1, 4);
        plot(sort(p_bbk)); xlim([1, J]), ylim([0, 1]); hold on
        plot([1, J], [0, 1]); hold off
       
    disp((sum(p < 0.025) + sum(p > 0.975))/J);

    p_L = U(:, 2) - tau.*tinv(0.975, dof);
    p_U = U(:, 2) + tau.*tinv(0.975, dof);
    disp((J - sum((p_L < 0.5) & (p_U > 0.5)))/J);
end