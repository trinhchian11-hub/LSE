function [gbestfitness, gbestx, gbesthistory] = LSE(N, MaxFEs, lb, ub, D, Func) 

FEs = 0;
X = lb + (ub - lb) .* rand(N, D);
f = inf(1, N);
gbesthistory = inf(1, MaxFEs);


% 计算初始适应度
for i = 1:N
    f(i) = Func(X(i, :));
    FEs = FEs + 1;
    if i == 1
        gbestfitness = f(i); gbestx = X(i, :);
    elseif f(i) < gbestfitness
        gbestfitness = f(i); gbestx = X(i, :);
    end
    gbesthistory(FEs) = gbestfitness;
end

% ---- 2. 主循环 (Main Loop) ----
generation = 0;
while FEs < MaxFEs
    generation = generation + 1;
    
    progress = FEs / MaxFEs;
    p_exploit = 0.05 + (0.95 - 0.05) * (progress)^2;

 scaling_factor = 0.9 ;
    decayFactor = (1 - progress^0.5)^3;
 
    range = ub - lb;
 


    for i = 1:N
        if FEs >= MaxFEs, break; end
        
        X_old = X(i, :);
        
      
        candidate_indices = 1:N; candidate_indices(i) = [];
        three_indices = candidate_indices(randperm(N - 1, 3));
        [~, sorted_sub_idx] = sort(f(three_indices));
        pBestIdx = three_indices(sorted_sub_idx(1));
        BaseVector = (1-progress) * X(pBestIdx, :) + progress * gbestx ;
       
  
    
        if rand > p_exploit
           
            rand_indices = candidate_indices(randperm(N - 1, 2)); 
            r1 = X(rand_indices(1), :); 
            r2 = X(rand_indices(2), :); 

            line_vec = r2 - r1;
            best_to_a_vec = gbestx - r1;

            t = dot(best_to_a_vec, line_vec) / (dot(line_vec, line_vec) + eps);
            t = max(0, min(1, t)); 
            Pb = r1 + t * line_vec;

         
            pertVec = scaling_factor * (Pb - X(i, :));


        else
          
           a = 1 + 4 * (1 - progress);
           phi = (rand(1, D) * 2 - 1) * pi;
           pert = exp(-phi.^2 / (2*a^2)) .* cos(5 * phi);
           pertVec = decayFactor * range .* pert ;
        end
        
      
        TrialVector = BaseVector + pertVec;
      
        % 边界处理
        flagub = TrialVector > ub;
        flaglb = TrialVector < lb;
        TrialVector(flagub) = (X_old(flagub) + ub(flagub)) / 2;
        TrialVector(flaglb) = (X_old(flaglb) + lb(flaglb)) / 2;
        
        % 评估和选择
        newf = Func(TrialVector);
        FEs = FEs + 1;
        
        if newf < f(i)
            f(i) = newf;
            X(i, :) = TrialVector;
            if newf < gbestfitness
                gbestfitness = newf;
                gbestx = TrialVector;
            end
        end
        
        if FEs <= MaxFEs
            gbesthistory(FEs) = gbestfitness;
        end
    end
end 
gbesthistory = gbesthistory(1:MaxFEs);
end