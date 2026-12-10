function tests = test_HGSsecant
% Unit tests for HGSsecant. Run from the repository root with runtests('test').
%
% Each residual callback returns its trial value as the composition, so a test
% can tell which composition the solver passes on.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 09/12/2026

tests = functiontests(localfunctions);
end

%% Fixtures
function setupOnce(testCase)
testCase.TestData.root = fileparts(fileparts(mfilename('fullpath')));
addpath(testCase.TestData.root);
end

function teardownOnce(testCase)
rmpath(testCase.TestData.root);
end

%% Tests
function testLinearResidual(testCase)
% A linear residual over the default wide bracket skips the quadratic estimate.
calls = containers.Map('KeyType','double','ValueType','any');
f = @(x,n) recordCall(calls,x,n,@(x) x - 900);

[Tp,~,flag] = HGSsecant(f,-1);

verifyEqual(testCase,flag,1);
verifyEqual(testCase,Tp,900,'AbsTol',1e-9);
verifyEqual(testCase,callValues(calls,1:3),[300 4000 2150]);
end

function testAcceptedRefinement(testCase)
% The parabola through the ends and the midpoint is exact, so the narrower bracket is adopted.
calls = containers.Map('KeyType','double','ValueType','any');
f = @(x,n) recordCall(calls,x,n,@(x) 1e-4*(x - 900)*(x + 5000));

[Tp,~,flag] = HGSsecant(f,-1,struct('epsx',1e-9,'epsy',1e-9));

verifyEqual(testCase,flag,1);
verifyEqual(testCase,Tp,900,'AbsTol',1e-6);
verifyEqual(testCase,callValues(calls,1:5),[300 4000 2150 800 1000],'AbsTol',1e-9);
% The first secant step starts from the composition of the adopted bracket end.
verifyEqual(testCase,callComposition(calls,6),800,'AbsTol',1e-9);
end

function testRejectedRefinement(testCase)
% The candidate bracket misses the root, so the original end compositions are kept.
calls = containers.Map('KeyType','double','ValueType','any');
f = @(x,n) recordCall(calls,x,n,@(x) (x/1000)^3 - 0.216);

[Tp,~,flag] = HGSsecant(f,-1,struct('epsx',1e-9,'epsy',1e-9,'dTp',10));

verifyEqual(testCase,flag,1);
verifyEqual(testCase,Tp,600,'AbsTol',1e-4);
x = callValues(calls,4:5);
verifyTrue(testCase,800 < x(1) && x(1) < x(2) && x(2) < 4000);
verifyEqual(testCase,callComposition(calls,6),300);
end

function testNoSignChange(testCase)
% A bracket without a sign change raises an error.
f = @(x,n) deal(x - 20,n);
verifyError(testCase,@() HGSsecant(f,-1,struct('xmin',25,'xmax',30)),'HGSsecant:noSignChange');
end

function testNonfiniteEnd(testCase)
% A nonfinite residual at an end raises an error.
f = @(x,n) deal(1/(x ~= 0) - 2 + x,n);
verifyError(testCase,@() HGSsecant(f,-1,struct('xmin',0,'xmax',2)),'HGSsecant:nonfiniteEnd');
end

function testIterationLimit(testCase)
% The iteration limit returns flag -1 with empty outputs.
calls = containers.Map('KeyType','double','ValueType','any');
f = @(x,n) recordCall(calls,x,n,@(x) x^5 - 1);
options = struct('xmin',0,'xmax',2,'maxiter',3,'epsx',1e-9,'epsy',1e-12,'fchange',1e-9);

[Tp,n,flag] = HGSsecant(f,-1,options);

verifyEqual(testCase,flag,-1);
verifyEmpty(testCase,Tp);
verifyEmpty(testCase,n);
verifyEqual(testCase,double(calls.Count),5);
end

function testBracketBelowEpsx(testCase)
% A step residual never meets epsy, so the search stops once the trial value is within epsx of both ends.
calls = containers.Map('KeyType','double','ValueType','any');
f = @(x,n) recordCall(calls,x,n,@(x) 2*(x >= 1) - 1);
options = struct('xmin',0,'xmax',2,'maxiter',1000,'epsx',1e-3,'epsy',0.5,'fchange',1e-9);

[Tp,n,flag] = HGSsecant(f,-1,options);

verifyEqual(testCase,flag,1);
verifyEqual(testCase,Tp,1,'AbsTol',1e-3);
verifyEqual(testCase,n,Tp);
verifyLessThan(testCase,double(calls.Count),20);
end

%% Helpers
function [y,nout] = recordCall(calls,x,n,residual)
% Record the trial value and the composition received, and return the trial value as the new composition.
calls(double(calls.Count) + 1) = {x,n};
y    = residual(x);
nout = x;
end

function x = callValues(calls,k)
% Trial values of the calls with indices k.
x = zeros(size(k));
for ii = 1:numel(k)
    call  = calls(k(ii));
    x(ii) = call{1};
end
end

function n = callComposition(calls,k)
% Composition received by call k.
call = calls(k);
n    = call{2};
end
