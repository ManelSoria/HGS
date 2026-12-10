function [Tp,n,flag] = HGSsecant(f,n0,options)
% Find a bracketed root using secant and bisection steps.
%
% :param f: Function handle accepting a trial value and composition and returning
%     the residual and updated composition.
% :param n0: Initial composition (mol).
% :param options: Optional secant solver settings. xmin and xmax bound the root,
%     maxiter limits iterations, and epsx and epsy set tolerances on the root and
%     residual. Defaults: xmin=300, xmax=4000, maxiter=200, epsx=5, epsy=1,
%     fchange=50, info=0, dTp=100 and maxrange=1500. The solve succeeds when the
%     residual is within epsy, and fails when the trial value comes within epsx of
%     both bracket ends first.
%
% :returns: Root, composition at the root and solver status. The status flag is 1 on
%     convergence and -1 for the iteration limit, a bracket narrower than epsx, a
%     nonfinite residual or a stalled step. A bracket without a sign change or with
%     a nonfinite residual at an end raises an error.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

%% Options

def.xmin = 300;
def.xmax = 4000;
def.maxiter = 200;
def.epsx = 5;
def.epsy = 1;
def.fchange = 50;
def.info = 0;
def.dTp = 100;
def.maxrange = 1500;

if exist('options','var') && ~isempty(options)
    fields = fieldnames(options);
    for ii = 1:length(fields)
        def.(fields{ii}) = options.(fields{ii});
    end
end


x1 = def.xmin ;
x2 = def.xmax ;
maxiter = def.maxiter;
epsx = def.epsx;
epsy = def.epsy;
fchange = def.fchange;
info =  def.info;
dTp = def.dTp;
maxrange = def.maxrange;

%% Evaluation of Max and Min T
if info
    fprintf('HGSsecant begins\n');
end
[y1,n1] = f(x1,n0); 
[y2,n2] = f(x2,n0);

% Both ends need a finite real residual to define a bracket.
if ~isfinite(y1) || ~isfinite(y2) || imag(y1)~=0 || imag(y2)~=0
    error('HGSsecant:nonfiniteEnd','HGSsecant found a nonfinite residual in bracket <[%g, %g]>: y1=(%e,%e) y2=(%e,%e)',...
       x1,x2,real(y1),imag(y1),real(y2),imag(y2));
end

if info
    fprintf('HGSsecant found x1=%e y1=%e x2=%e y2=%e\n',x1,y1,x2,y2);
end

Tp=[];
n=[];

% A root at an end returns that end, for example Tp=300 with flag=1.
if y1 == 0
    Tp = x1; n = n1; flag = 1;
    return
end
if y2 == 0
    Tp = x2; n = n2; flag = 1;
    return
end

% The ends must bracket a sign change.
if y1*y2 > 0
    if info
        plotforerror(x1,x2,15);
    end
    error('HGSsecant:noSignChange','HGSsecant found no sign change in bracket <[%g, %g]>: y1=%e y2=%e; set info=1 to see plot',x1,x2,y1,y2);
end

if x2-x1 > maxrange  % Try to fit to a parabola and solve the eq.
   x3 = (x2+x1)/2;
   [y3,~] = f(x3,n0); 
   a = (y1 -(y2-y3)/(x2-x3)*x1 - y3 + x3*(y2-y3)/(x2-x3)) / (x1^2 + (x1-x3)*(x3^2-x2^2)/(x2-x3) - x3^2);
   b = (y2-y3+a*x3^2-a*x2^2) / (x2-x3);
   c = y3 - a*x3^2 - b*x3;
   disc = b^2-4*a*c;

   % A linear residual (a = 0) or a parabola without real roots gives no estimate.
   if a ~= 0 && isreal(disc) && disc >= 0
       % The parabola crosses zero once between the ends; only that root can narrow the bracket.
       xsol = (-b + [1 -1]*sqrt(disc))/(2*a);
       xsol = xsol(xsol > x1 & xsol < x2);
       if ~isempty(xsol)
           % Keep the narrower bracket inside the original one.
           x1p = max(xsol(1)-dTp,x1);
           x2p = min(xsol(1)+dTp,x2);
           [y1p,n1p] = f(x1p,n0);
           [y2p,n2p] = f(x2p,n0);
           % Adopt the narrower bracket and its compositions only if it still brackets the root.
           if isreal(y1p) && isreal(y2p) && y1p*y2p < 0
               x1 = x1p; y1 = y1p; n1 = n1p;
               x2 = x2p; y2 = y2p; n2 = n2p;
           end
       end
   end
end

flag=-1; % We assume we are not solving it
Bisec = 0;
for ii=1:maxiter
        
    if Bisec % If limits are close, switch to bisection algorithm
        xc = (x1+x2)/2; 
        Bisec = 0;
    else
        xc = x1-y1*(x2-x1)/(y2-y1); % Secant method
    end
   
    if xc-x1 < x2-xc % Next iteration is closer to x1
        n=n1;
    else
        n=n2;
    end
    
    [yc,n]=f(xc,n); % Compute next value
    
    
    if info
       fprintf('ii=%d x1=%e y1=%e xc=%e yc=%e x2=%e y2=%e \n',ii,x1,y1,xc,yc,x2,y2);
    end
    
    % The residual is within epsy: returns the root, for example Tp=2853.39 with flag=1.
    if abs(yc) <= epsy
        flag = 1;
        Tp = xc;
        return
    end

    % A nonfinite residual or a step onto an end cannot progress: returns flag=-1.
    if ~isfinite(yc) || imag(yc)~=0 || xc == x1 || xc == x2
        n = [];
        return
    end
    % The trial value is within epsx of both ends while the residual is above epsy: returns flag=-1.
    if xc-x1 < epsx && x2-xc < epsx
        n = [];
        return
    end
    
    if yc*y1>0 % Change limits
        if x2 - xc < fchange || xc - x1 < fchange
            Bisec = 1;
        end
        y1=yc;
        x1=xc;
        n1=n;
    else
        if x2 - xc < fchange || xc - x1 < fchange
            Bisec = 1;
        end
        y2=yc;
        x2=xc;
        n2=n;
    end
    
end

% The iteration limit was reached: returns flag=-1.
n = [];

    function plotforerror(x1,x2,n)
        xv=linspace(x1,x2,n);
        for i=1:numel(xv)
            yv(i)=f(xv(i),n0);
        end
        figure
        plot(xv,yv,'o-');
        title('HGSsecant failed to solve this function');
    end
end

