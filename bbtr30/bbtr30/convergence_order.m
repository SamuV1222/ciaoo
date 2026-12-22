% Calcola ordine di convergenza
for i = 2:length(h_values)
    p_L2 = log(err_L2_values(i-1)/err_L2_values(i)) / log(h_values(i-1)/h_values(i));
    p_H1 = log(err_H1_values(i-1)/err_H1_values(i)) / log(h_values(i-1)/h_values(i));
    
    fprintf('h: %.4f -> %.4f, p_L2: %.3f, p_H1: %.3f\n', ...
            h_values(i-1), h_values(i), p_L2, p_H1);
end

% Plot convergenza
loglog(h_values, err_L2_values, 'ro-', 'DisplayName', 'L2 error');
hold on;
loglog(h_values, err_H1_values, 'bs-', 'DisplayName', 'H1 error');
loglog(h_values, h_values.^2, 'k--', 'DisplayName', 'O(h^2)');
loglog(h_values, h_values, 'g--', 'DisplayName', 'O(h)');
xlabel('h'); ylabel('Error'); legend;