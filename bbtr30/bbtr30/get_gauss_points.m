function [points, weights] = get_gauss_points(order)
    % Punti di Gauss per triangolo di riferimento
    
    if order == 2  % 3 punti - ordine 2
        points = [
            1/6, 1/6;
            2/3, 1/6; 
            1/6, 2/3
        ];
        weights = [1/6; 1/6; 1/6];
        
    elseif order == 5  % 7 punti - ordine 5 (quello che ti serve)
        a = 0.797426985353087;
        b = 0.101286507323456;
        c = 0.470142064105115;
        d = 0.059715871789770;
        
        points = [
            1/3, 1/3;
            a, b;
            b, a;
            b, b;
            c, d;
            c, c;
            d, c
        ];
        
        w1 = 0.225000000000000;
        w2 = 0.125939180544827;
        w3 = 0.132394152788506;
        
        weights = [w1; w2; w2; w2; w3; w3; w3];
    else
        error('Ordine non implementato');
    end
end