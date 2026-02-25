function [f, g] = myobjective(z, A)

    n = size(A, 1);
    B = A - z * eye(n);
    

    [L, U, P] = lu(B);
    
    % --- 1. Calcolo di f = det(B) ---
    detU = prod(diag(U));
    
    swap = 0;
    copyP = full(P); 
    
    for j = 1:n 
        if copyP(j, j) ~= 1 
            for k = j+1:n
                if copyP(k, j) == 1 
                    copyP([j, k], :) = copyP([k, j], :); % swap righe
                    swap = swap + 1; 
                    break;
                end
            end
        end
    end
    detP = (-1)^swap;
    
    f = detU / detP;
    
    % --- 2. Calcolo di g = 1 / trace(inv(B)) ---
    
    % Disabilitiamo i warning
    warning('off', 'MATLAB:nearlySingularMatrix');
    warning('off', 'MATLAB:illConditionedMatrix');
    warning('off', 'MATLAB:singularMatrix');
    
    try 
        Pf = full(P);
        Lf = full(L);
        Uf = full(U);
        
        InvB = Uf \ (Lf \ Pf);
        
        tr_invB = trace(InvB);       
    catch                            
        tr_invB = Inf;               % se qualcosa va storto (nan) nel try pongo a inf
    end
    
    % Riabilitiamo warning
    warning('on', 'MATLAB:nearlySingularMatrix');
    warning('on', 'MATLAB:illConditionedMatrix');
    warning('on', 'MATLAB:singularMatrix');
    
    % Se la traccia è infinita o NaN, g tende a 0 (perché g ~ 1/inf)
    if isinf(tr_invB) || isnan(tr_invB)
        g = 0;
    else
        g = 1 / tr_invB;
    end
end