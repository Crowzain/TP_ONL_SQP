function [xk, lam, k, flag] = SQP( ...
    fcout, hcout, x0, lam0, itermax, tol, solver_algorithm, seed, alph)

%SQP
%---
%fcout(function_handle)
%hcout(function_handle)
%x0(double)(nx1): la solution initiale
%lambda(double)(mx1): les variables duales initiales
%itermax(integer): le nombre maximum d'itérations de SQP
%tol(double): la tolérance sur le critère d'arrêt
%solver_algorithm(integer): l'algorithme de résolution du système linéaire KKT
%---                    ----0: default matlab backslash 
%---                    ----1: GMRES
%seed(integer): la graine pour la génération des variables aléatoires
%alph(double): paramètre pour la régularisation (si contraintes d'inégalité)

%Retourne 
%x(double)(nx1): la solution optimale obtenue
%lambda(double)(mx1): les variables duales optimales
%iter(integer): le nombre d'itération quand l'algorithme s'est arrete
%flag(integer): le code d'erreur a la sortie du programme
%---                    -----   -1: convergence atteinte
%---                    -----(1-4): divers codes d'erreur de GMRES
%---                    -----    5: convergence non atteinte (itération max atteinte)


xk = x0;

n = length(xk);
m = hcout(xk);

if isempty(seed)
    seed = 42;
end

%on génère aleatoirement les multiplicateurs de Lagrange initiaux si
%non fournis
if isempty(lam0)
    rng(seed, "twister");
    lam = rand(m,1);
else
    lam = lam0;
end

flag = 0;
k = 0;

while k  < itermax && flag == 0
    k = k+1;
    %etape 1: calcul des gradients, jacobiennes et hessiennes
    if nargin > 8
        [~, gf, Hf] = fcout(xk, alph);
    else
        [~, gf, Hf] = fcout(xk);
    end

    [yh, Jh, H] = hcout(xk);
    Lk = Hf;
    for i=1:length(H)
        Lk = Lk + lam(i)*H{i};
    end

    %construction d'une matrice creuse si les blocs le sont
    if issparse(Lk) && issparse(Jh)
        A = [Lk Jh'; Jh sparse(m,m)];
    else
        A = [Lk Jh'; Jh zeros(m,m)];
    end
    
    %etape 2: determination du point-selle du probleme quadratique
    b = -[gf; yh];
    if solver_algorithm == 1
        [dmu_vect, flag] = gmres(A, b, [], tol, itermax);
    else
        dmu_vect = A\b;
    end

    %etape 3: maj des vecteurs
    dk = dmu_vect(1:n);
    lam = dmu_vect(n+1:end);
    xk = xk + dk;
    if norm(gf + Jh'*lam, "inf") < 0.5*tol
        flag = -1;
    end
end

if k == itermax
    flag = 5; %convergence non atteinte
end
return
end
