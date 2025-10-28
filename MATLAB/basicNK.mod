% this is a basic NK model we studied in AM II

% ----------------------------------------------------------------

% variable (all linearized i.e., log-deviation)

var y y_n inflation R n a u v; 

% (1) y         -- output
% (2) y_n       -- natural level of output (flexible price)
% (3) inflation -- inflation rate: P_t/ P_{t-1}
% (4) R         -- nominal interest rate
% (5) n         -- labor


% (6) a         -- productivity
% (7) u         -- cost push shock
% (8) v         -- monetary policy shock

% exogenous shock

varexo  e_a e_u e_v;

% ----------------------------------------------------------------

% parameters 

parameters  ssigma bbeta pphi aalpha ttheta eepsilon kkappa ppsi_y ppsi_inflation rrho_a rrho_u rrho_v;

% (1) ssigma      -- risk-aversion
% (2) bbeta       -- time discount factor
% (3) pphi        -- inverse Frisch labor elasticity
% (4) aalpha      -- capital share
% (5) ttheta      -- price stickiness
% (6) eepsilon    -- elasticity of substitution
% (7) kkappa      -- coefficient of output in NKPC
% (8) ppsi_y       -- monetary policy parameter, output response
% (9) ppsi_inflation --  monetary policy parameter, inflation response
% (10) rrho_a 
% (11) rrho_u
% (12) rrho_v

% specify values

ssigma = 1;
bbeta  = 0.99;
pphi   = 1;
aalpha = 0.33;
ttheta = 0.75;
eepsilon = 11;
kkappa = (1 - ttheta)*(1 - bbeta* ttheta)/ttheta * (1 - aalpha)/(1 - aalpha + aalpha * eepsilon)*(ssigma + (pphi + aalpha)/(1 - aalpha));
ppsi_y = 0.2;
ppsi_inflation = 1.5;

rrho_a = 0.95;
rrho_u = 0;
rrho_v = 0.5;

% model

model;

% (1) euler equation
y = y(+1) - 1/ssigma *(R - inflation(+1));

% (2) NKPC
inflation = bbeta * inflation(+1) + kkappa * (y - y_n) + u;

% (3) Taylor rule
R = ppsi_y * y + ppsi_inflation * inflation + v;

% (4) production function
y = a + (1 - aalpha) * n;

% (5) definition of y_n
y_n = (1 + pphi)/(pphi + aalpha + ssigma - aalpha*ssigma)*a; 

% (6)- (8) AR(1) processes of shocks
a = rrho_a * a(-1) + e_a;
u = rrho_u * u(-1) + e_u;
v = rrho_v * v(-1) + e_v;

end;

% steady_state_model;

% end;

resid(1);

shocks;
var e_a = 1;
var e_u = 1;
var e_v = 1;
end;

stoch_simul(irf = 20, order = 1);


