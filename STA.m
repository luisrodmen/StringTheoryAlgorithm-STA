% String Theory Algorithm
function [best_fitness,top_position,historyBestFitness,stringPositions]=STA(numberOfStrings,Maximun_iterations,lb,ub,dim,fobj,cross)

% ************* Initialize parameters *************

% Best string (indiviual)
top_position=zeros(1,dim);
% Best fitness in the experiment
best_fitness=inf;
% Initialize the string population
stringPositions=initialization(numberOfStrings,dim,ub,lb);
% History to performance of best fitness
historyBestFitness=zeros(1,Maximun_iterations);
% Combination stringns (probability)
pC = round(numberOfStrings * cross);
if mod(pC,2) == 0
    nopC = pC;
else
    nopC = pC+1;
end
% Counter of iterations
iter=0;
% Vector with the Fitness and Forces
Total = zeros(1,dim);
vecFit = zeros(numberOfStrings,1);
CoulombForces = zeros(numberOfStrings,dim);
OrderedCoulombForces = zeros(numberOfStrings,dim);
individual = zeros(1,dim);
for i = 1: 1: dim
    individual(i) = i;
end
%   Amplitude, maximum value to "y" in the Randomness method
Amp = 2;

% ************* Initialize parameters *************

% Loop by iterations
while iter<Maximun_iterations
    for i=1:size(stringPositions,1)  
        
        % Return back the strings that go beyond the boundaries of the
        % search space (Code from S. Mirjalili in GWO)
        Flag4ub=stringPositions(i,:)>ub;
        Flag4lb=stringPositions(i,:)<lb;
        stringPositions(i,:)=(stringPositions(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;               
        
        % Calculate objective function for each string
        fitness=fobj(stringPositions(i,:));
        vecFit(i,1) = fitness;
        
        % Update The best Fitness
        if fitness<best_fitness 
            best_fitness=fitness;
            top_position=stringPositions(i,:);
            bestfit = i;
        end
        
    end
    
%   Crossover
    [Ord,Ind] = sort(vecFit(:,1));
    parent = stringPositions(Ind(1),:);
    stringPositions = crossoverFunction(stringPositions,parent,nopC,Ind);
    
%   Randomness Method (Equation 2 for the paper)
    S = RandomnessWavesMethod(dim,Amp,iter);
    
%   The parameter "a" decreases throughout the iterations.
    a=1.11-iter*((1.11)/Maximun_iterations);
    
    for i=1:size(stringPositions,1)
        for j=1:size(stringPositions,2)
            % Coulomb's Law (Equation 4 for the paper)
            K = 9E9;
            % Charges
            q1 = vecFit(bestfit,1);
            q2 = vecFit(i,1);
            % Distance
            d1 = top_position(j);
            d2 = stringPositions(i,j);
            % Forces
            F = K * ( q1*q2 / (abs(d1-d2) + eps).^2);
            CoulombForces(i,j) = F;
        end
        
        B = CoulombForces(i,:);
        for e=1:1:dim            
            [M,I] = max(B);
            Total(1,I) =  e/dim;
            B(I) = -inf;
        end
        % Coulomb’s law with ranking (Figure 4 in the paper)        
        OrderedCoulombForces(i,:) = Total;   
       
    end
	
    % Update all positions of the strings population
    for i=1:size(stringPositions,1)
        for j=1:size(stringPositions,2)
           % Switching between the electromagnetic and gravitational forces (Equation 5 for the paper)            
            if (0.5<rand())
                A = (OrderedCoulombForces(i,j)*a) * 1;
            else
                A = (OrderedCoulombForces(i,j)*a) * -1;
            end
            
            % Final Equation of the STA (Equation 6 in the paper)
            C = S(j);
            Distances = abs(C*top_position(j) - stringPositions(i,j));
            stringPositions(i,j) = (top_position(j) + A*Distances);
        end
    end
    iter=iter+1;    
    historyBestFitness(iter)=best_fitness;
end
end

% ***** Randomness Method Function (Equation 2 for the paper) *****
function [ S ] = RandomnessWavesMethod(dim,A,ll)
    t = ll+2;
    dimensions = dim*3;
    over = round(dimensions*.35);
    bound = dimensions - dim;
    range = bound - over;
	L = dimensions;
    individual = zeros(1,dimensions);
    onda1 = zeros(1,dimensions);
    for i = 1: 1: dimensions
        individual(i) = i;
    end
    % Propagation velocity
    velocity = 10;
    % n (normal modes)
    n = 5;
    % Bn ** The coefficients "an" to "Bn > 1", which give the amplitude of the successive harmonics
    Bn = 2;

    for i = 1: 1: dimensions
        % Wn = sqrt(T/p) * (n*pi/L); (Equation 3 in the paper)
		Wn = velocity * (n*pi/L);
        
        % y(x,t) = sum from n=1 to inf Cos(Wn * t) * Sin(n*pi*x/L) (Equation 2 in the paper)
        for j=1:1:n
            onda1(i) = onda1(i) + ((Bn * cos(Wn*t) * sin(j*pi*individual(i)/L)));
        end
    end
%     figure; plot(onda1);

    % Avoid the initial overshoot (Figure 2 in the paper)
    avoid =  over + randperm(range-1);
    new = onda1(1,[avoid:avoid+dim]);
    auxleon = max(abs(new));
    onda2 = new/auxleon;
    S = A * onda2;
end
% ***** Randomness Method Function (Equation 2 for the paper) *****

% ******* Crossover Function  *******
function [ stringPositions ] = crossoverFunction( stringPositions, Padre, noPc,Ind)
    [indi, dim] = size(stringPositions);
    aux = indi;
    for i=2:noPc:2
        cr = round((indi-1)*rand()+1);
        for j=1:dim
            if Padre(1,j) < stringPositions(cr,j)
                lbc = Padre(1,j);
                upc = stringPositions(cr,j);
            else
                lbc = stringPositions(cr,j);
                upc = Padre(1,j);
            end
            [izq, der] = boxplot(dim,lbc, upc);
            stringPositions(Ind(aux),j) = izq;
            stringPositions(Ind(aux-1),j) = der;
        end
        aux = aux - 2;
    end
end
% ******* Crossover Function  *******

% *** Boxplot method Function (Equation 5 in the paper) ***
function [ izquierda, derecha ] = boxplot(dim, lb, ub )

individual = zeros(1,dim);
for i = 1: 1: dim
    individual(i) = (rand()*(ub - lb )) + lb;
end

ordered = sort(individual);
Per25 = (25/100) * dim;
Per75 = (75/100) * dim;

if mod(Per25,1) == 0
    RP25 = (ordered(Per25) + ordered(Per25+1) / 2);
else
    RP25 = ordered(ceil(Per25));
end
if mod(Per75,1) == 0
    RP75 = (ordered(Per75) + ordered(Per75+1) / 2);
else
    RP75 = ordered(ceil(Per75));
end

izquierda = RP25;
derecha = RP75;

end
% *** Boxplot method Function (Equation 5 in the paper) ***

% ***** This function initialize the first population of search agents (Code from S. Mirjalili in GWO)
% *****
function stringPositions=initialization(numberOfStrings,dim,ub,lb)

Boundary_no= size(ub,2); % numnber of boundaries

% If the boundaries of all variables are equal and user enter a signle
% number for both ub and lb
if Boundary_no==1
    stringPositions=rand(numberOfStrings,dim).*(ub-lb)+lb;
end

% If each variable has a different lb and ub
if Boundary_no>1
    for i=1:dim
        ub_i=ub(i);
        lb_i=lb(i);
        stringPositions(:,i)=rand(numberOfStrings,1).*(ub_i-lb_i)+lb_i;
    end
end
end
% ***** This function initialize the first population of search agents (Code from S. Mirjalili in GWO)
% *****
