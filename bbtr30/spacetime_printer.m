function spacetime_printer(matrix_h1, valori_dt, geom, u_h)
    
    % MATRICE DEGLI ERRORI 
    % Stampiamo i valori numerici dell'errore H1
    fprintf('\n======================================================\n');
    fprintf('          MATRICE DEGLI ERRORI (Norma H1)             \n');
    fprintf('======================================================\n');
    disp(matrix_h1);

    % CALCOLO PENDENZA DIAGONALE 
    err_diag = diag(matrix_h1); % Prende gli elementi sulla diagonale
    p_diag = log2(err_diag(1:end-1) ./ err_diag(2:end));
    
    fprintf('\n======================================================\n');
    fprintf('       PENDENZA SULLA DIAGONALE (Test Incrociato)      \n');
    fprintf('======================================================\n');
    for k = 1:length(p_diag)
        fprintf('Raffinamento %d -> %d: p = %.3f\n', k, k+1, p_diag(k));
    end
        
    % MATRICE DELLE PENDENZE TEMPORALI 
    % Calcola l'ordine di convergenza p 
   
    p_temp = log2(matrix_h1(:, 1:end-1) ./ matrix_h1(:, 2:end));
    
    fprintf('\n======================================================\n');
    fprintf('       MATRICE PENDENZE TEMPORALI (Orizzontali)       \n');
    fprintf('      (Analisi della convergenza rispetto a dt)       \n');
    fprintf('======================================================\n');
    disp(p_temp);
    
    % MATRICE DELLE PENDENZE SPAZIALI 
    % Calcola l'ordine di convergenza p
    p_spaz = log2(matrix_h1(1:end-1, :) ./ matrix_h1(2:end, :));
    
    fprintf('\n======================================================\n');
    fprintf('        MATRICE PENDENZE SPAZIALI (Verticali)         \n');
    fprintf('       (Analisi della convergenza rispetto a h)       \n');
    fprintf('======================================================\n');
    disp(p_spaz);
    
    % --- GRAFICI ---
    
    % Grafico Diagonale 
    % Rappresenta la convergenza quando raffiniamo entrambi
    figure(10); clf;
    err_diag = diag(matrix_h1);
    
    loglog(valori_dt, err_diag, '-bs', 'LineWidth', 2, 'MarkerFaceColor', 'b');
    grid on;
    xlabel('\Delta t (e h dimezzato)');
    ylabel('Errore H1');
    title('Convergenza sulla Diagonale (Spazio + Tempo)');
    
    % Soluzione Finale 
    figure(11); clf;
    trisurf(geom.elements.triangles, geom.elements.coordinates(:,1), ...
            geom.elements.coordinates(:,2), u_h(:,end));
    colorbar; 
    view(3);
    
end