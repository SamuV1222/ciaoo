function error_printer(geom,x_values,N_t,errori_L2,errori_h1,u_h)

    % Calcolo usando polyfit sui logaritmi

log_h = log(x_values);
log_error_L2 = log(errori_L2);
log_error_H1 = log(errori_h1);

% Estraggo i coefficienti
p_L2_fit = polyfit(log_h, log_error_L2, 1);
p_H1_fit = polyfit(log_h, log_error_H1, 1);


    fprintf('Errori L2: %s\n', num2str(errori_L2, '%.2e  '));
    fprintf('Errori H1: %s\n', num2str(errori_h1, '%.2e  '));
    fprintf('Ordine convergenza L2: p = %.3f\n', p_L2_fit(1));
    fprintf('Ordine convergenza H1: p = %.3f\n', p_H1_fit(1));


%ci si aspetta che l'errore sia effettivamente 0, perché la teoria ci dice
%che u(x,y) = x sia perfettamente approssimabile dai metodi finiti di
%ordine 1

if N_t > 1

    figure(2);
    plot(log_h, log_error_H1, '-o');
    grid on;
    
    xlabel('delta t');
    ylabel('Errore H1');
    title('Convergenza errore H1');
    
    figure(3);
    plot(log_h, log_error_L2, '-o');
    grid on;
    
    xlabel('delta t');
    ylabel('Errore L2');
    title('Convergenza errore L2');

else

    figure(2);
    plot(log_h, log_error_H1, '-o');
    grid on;
    
    xlabel('lato max');
    ylabel('Errore H1');
    title('Convergenza errore H1');
    
    figure(3);
    plot(log_h, log_error_L2, '-o');
    grid on;
    
    xlabel('lato max');
    ylabel('Errore L2');
    title('Convergenza errore L2');
end

% Grafico soluzione
T=geom.elements.triangles;
X= geom.elements.coordinates(:,1);
Y= geom.elements.coordinates(:,2);

% Fissiamo il passo temporale effettivo (nel tuo caso 0.0625)

% --- FIGURA 1: Il primissimo passo (La cupola sta nascendo) ---
figure(4);
trisurf(T, X, Y, u_h(:, 1));
title('Soluzione al passo k = 1 (Inizio Transitorio)');

colorbar;
drawnow;

% --- Ciclo per gli altri passi ---
for k = 1:N_t
    
    % FIGURA 2: Passo 3 (La cupola si sta gonfiando)
    if k == 4
        figure(5);
        trisurf(T, X, Y, u_h(:, k));
        title('Soluzione al passo k = 4 (Crescita)');
        
        colorbar; 
        drawnow;
    end
    
    % FIGURA 3: Passo 7 (La cupola è quasi a regime)
    if k == 8
        figure(6);
        trisurf(T, X, Y, u_h(:, k));
        title('Soluzione al passo k = 8 (Fase Avanzata)');
       
        colorbar; 
        drawnow;
    end
    
    % FIGURA 4: Ultimo passo (Stato stazionario di equilibrio)
    if k == N_t
        figure(7);
        trisurf(T, X, Y, u_h(:, k));
        title(sprintf('Soluzione al passo finale (Equilibrio)'));
        
        colorbar;  
        drawnow;
    end
end