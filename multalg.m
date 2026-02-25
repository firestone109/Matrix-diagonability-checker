function [l, m, flag] = multalg(A, l0, toll, it, maxit)

  n = size(A, 1);
  l = l0;
  m = 1; 
  calls = 0;
  history = zeros(it, 1); 

  % controlli
  if it < 2
      error('Le iterazioni devono essere almeno due!');
  end
  if maxit < it
      error('Il numero massimo di iterazioni deve essere maggiore o uguale al numero di iterazioni standard!');
  end
  
  % Fase 1: Newton standard
   for k = 1:it
        [f, g] = myobjective(l, A); 
        calls = calls + 1;

        history(k) = abs(g); 
        newL = l + g; 
   
        if abs(newL - l) < toll && abs(f) < toll && abs(g) < toll
            l = newL;
            m = 1;
            flag = 1;
            return;
        end
        % non converge (possibile autovalore multiplo), si continua con il metodo di Newton standard
        l = newL;
   end

  % Fase 2 : Stima di m per criterio arresto
  stima_m = 2;

  if history(end-1) > toll && history(end) > 0
      ratio = abs(history(end)) / abs(history(end-1)); 

                                             
      if ratio < 1 && abs(1 - ratio) > eps
          stima_m = max(2, round(1 / (1 - ratio))); 
      end
  end

  % Fase 3: Newton modificato
  flag = 0;
  for iteraz_m = stima_m:n 
      l_curr = l0; 

      for step = 1:maxit
          if calls >= 10 * maxit
              flag = 0;
              return;
          end
          
          
          [~, g] = myobjective(l_curr, A); 
          calls = calls + 1;
          newL = l_curr + iteraz_m * g; 

          if abs(newL - l_curr) < toll
              l = newL;
              m = iteraz_m;
              flag = 1;
              return;
          end

          l_curr = newL;
      end
  end
end