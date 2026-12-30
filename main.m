%_______________________________________________________________________________________________________________%
%  String Theory Algorithm (STA)
%  Version 1.0 - 2026
%
%  L. Rodriguez, O. Castillo, M. Garcia, J. Soria. "A new meta-heuristic optimization 
%  algorithm based on a paradigm from physics: string theory"
%  Journal of Intelligent & Fuzzy Systems: Applications in Engineering and Technology. 2021;41(1):1657-1675. 
%  doi:10.3233/JIFS-210459
  
% A New Meta-heuristic Optimization Algorithm Based on the String Theory Paradigm from Physics
% https://doi.org/10.1007/978-3-030-82288-0
%_______________________________________________________________________________________________________________%

clear all
clc

% *** Parameters in the String Theory Algorithm ***
totalNumberStrings=30;
iterations=500;
crossoverPercentage=0.6;
% *** Parameters in the String Theory Algorithm ***

% ***** Problem to be solved *****
dim = 30;
lb = -100;
ub = 100;
objfunct = objectiveFunction;
% ***** Problem to be solved *****

% ******* String Theory Algorithm *******
[bestFitness,bestStringPosition,historyFitness,Strings]=STA(totalNumberStrings,iterations,lb,ub,dim,objfunct,crossoverPercentage);
% ******* String Theory Algorithm *******

% ******* Plotting the results *******
figure;

g1 = subplot(2,1,1);
m = plot(historyFitness);
set(m, 'LineWidth', 2, 'Color', 'b');
xlabel('Iterations');
ylabel('Best Fitness');
title('History Fitness of the STA');
axis tight;

g2 = subplot(2,1,2);
l = plot(historyFitness);
set(l, 'LineWidth', 2, 'Color', 'g');
xlabel('Iterations');
ylabel('Best Fitness')
ylim([0, max(historyFitness)*0.05]);
title('Zoom in on the convergence zone');
grid on;

pos1 = get(g1, 'Position');
pos2 = get(g2, 'Position');
pos1(2) = pos1(2) + 0.03; 
pos1(4) = pos1(4) - 0.04; 
pos2(4) = pos2(4) - 0.04;
set(g1, 'Position', pos1);
set(g2, 'Position', pos2);

fprintf('Best Fitness: %.40f (Scientific notation: %.2e)\n', bestFitness, bestFitness);
% ******* Plotting the results *******
