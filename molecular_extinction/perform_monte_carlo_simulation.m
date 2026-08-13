function results = perform_monte_carlo_simulation(h, T, P, sigma_r_all, constants, mc)
num_h = length(h);
num_lambda = length(sigma_r_all);
extinction_samples = zeros(num_h, num_lambda, mc.num_trials);

for trial = 1:mc.num_trials
    T_rand = T + mc.temp_uncertainty*randn(size(T));
    P_rand = P + mc.press_uncertainty*randn(size(P));
    N_rand = P_rand./(constants.kB.*T_rand);
    for i = 1:num_lambda
        extinction_samples(:,i,trial) = N_rand .* sigma_r_all(i);
    end
end
results.extinction = mean(extinction_samples,3);
results.std_dev = std(extinction_samples,0,3);

end