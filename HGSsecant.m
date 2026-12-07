function [Tp,n,flag] = HGSsecant(f,n0,options)
% Find a bracketed root using secant and bisection steps.
%
% :param f: Function handle accepting a trial value and composition and returning
%     the residual and updated composition.
% :param n0: Initial composition (mol).
% :param options: Optional secant solver settings. xmin and xmax bound the root,
%     maxiter limits iterations, and epsx and epsy set tolerances on the root and
%     residual. Defaults: xmin=300, xmax=4000, maxiter=200, epsx=5, epsy=1,
%     fchange=50, info=0, dTp=100 and maxrange=1500.
%
% :returns: Root, composition at the root and solver status. The status flag is 1 on
%     convergence and -1 at the iteration limit. An unbracketed root raises an error.

% By Caleb Fuster, Manel Soria and Arnau Miró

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

if imag(y1)~=0 || imag(y2)~=0
    error('HGSsecant found imaginary numbers in initial range y1=(%e,%e) y2=(%e,%e)\n',...
       real(y1),imag(y1),real(y2),imag(y2) );
end

if info
    fprintf('HGSsecant found x1=%e y1=%e x2=%e y2=%e\n',x1,y1,x2,y2);
end

Tp=[];
n=[];

if y1*y2 > 0 % No sign change, sorry !
    flag=-2; % Initial sign change not found
    if info
        plotforerror(x1,x2,15);
    end
    error('HGSsecant failed to find initial sign change; set info=1 to see plot\n');
end

if x2-x1 > maxrange  % Try to fit to a parabola and solve the eq.
   x3 = (x2+x1)/2;
   [y3,~] = f(x3,n0); 
   a = (y1 -(y2-y3)/(x2-x3)*x1 - y3 + x3*(y2-y3)/(x2-x3)) / (x1^2 + (x1-x3)*(x3^2-x2^2)/(x2-x3) - x3^2);
   b = (y2-y3+a*x3^2-a*x2^2) / (x2-x3);
   c = y3 - a*x3^2 - b*x3;
   
   % Solution of the parabola
   xsol(1) = (-b+sqrt(b^2-4*a*c))/(2*a);
   xsol(2) = (-b-sqrt(b^2-4*a*c))/(2*a);
   
   if xsol(1) >= x1
       x1p = xsol(1)-dTp;
       x2p = xsol(1)+dTp;
   else
       x1p = xsol(2)-dTp;
       x2p = xsol(2)+dTp;
   end
   
   % Don't allow the current range to extend the range specified
   if x1p < x1
      x1p = x1;
   end
   if x2p > x2
      x2p = x2;
   end
   
   [y1p,n1] = f(x1p,n0); 
   [y2p,n2] = f(x2p,n0); 
   
   if y1p*y2p < 0 % Parabola method is okey
        x1 = x1p;
        y1 = y1p;
        x2 = x2p;
        y2 = y2p;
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
    
    if abs(yc)<epsy || (abs(xc-x1)<epsx && abs(x2-xc)<epsx )% Stop if it is solved
        flag = 1;
        Tp=xc;
        break;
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

