% run this file to get the result of the benchmark GK model

% file description: 

% (1) 'parameter_ss.m': calibrate parameters and solve steady states

% (2) 'benchmark.mod': mod file to solve the model using DYNARE.

% incorporate paramters and steady state values

[ParameterValues, SteadyStates] = GK_parameterSS();

% 2(a). Initialize parameter values

incorporate_parameterSS_GK;

% ---------------------------------------------------------

% 3. solve the model

dynare GK.mod noclearall

% ---------------------------------------------------------

% (4) save model solution status and impulse response functions 

impulseResponses_benchmark = struct('statusFlag',[], 'A',[],'crisis',[]);

% if Blanchard Kahn condition is satisfied, save the impulse responses.

if sum(abs(oo_.dr.eigval)>1) == M_.nsfwrd 

     impulseResponses_benchmark.statusFlag = 1;

     impulseResponses_benchmark.A = struct('Y',Y_e_A,'K',K_e_A,'C',C_e_A,...
          'N', N_e_A, 'pphi',pphi_e_A,'q',q_e_A,'I',I_e_A,'Oomega',Oomega_e_A, 'nnu',nnu_e_A);

     impulseResponses_benchmark.crisis = struct('Y',Y_e_crisis,'K',K_e_crisis,'C',C_e_crisis,...
     'N', N_e_crisis, 'pphi',pphi_e_crisis,'q',q_e_crisis,'I',I_e_crisis,'Oomega',Oomega_e_crisis, 'nnu',nnu_e_crisis);

elseif sum(abs(oo_.dr.eigval)>1) < M_.nsfwrd 

     impulseResponses_benchmark.statusFlag =  0;  % Indeterminacy, flag = 0

else 
     impulseResponses_benchmark.statusFlag = -1; % unstable solution, flag = 1;

end

% plot the impulse responses

AllNamefields = fieldnames(impulseResponses_benchmark);

AllshockNames = AllNamefields(2:end);

AllvariableNames = fieldnames(impulseResponses_benchmark.(AllshockNames{2}));

for j = 1:2

	figure

	for i = 1:9;

		shockName = AllshockNames{j};

		variableName = AllvariableNames{i};

		subplotName = ['subplot' num2str(i)];

		subplotName = subplot(3,3,i);

		subplot(3,3,i)

		plot(impulseResponses_benchmark.(shockName).(variableName),'b','LineWidth',2)

		title((variableName))

		set(subplotName,'FontSize',13,'XGrid','on','YGrid','on','box','off');

	end

end




