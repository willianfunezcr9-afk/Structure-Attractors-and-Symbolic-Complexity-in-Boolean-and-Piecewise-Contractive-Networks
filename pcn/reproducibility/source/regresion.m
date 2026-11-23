function[sortie] = regresion(x,y)

% esta funcion da la pendiente de la regresion
% lineal de los datos x,y tales que y=y(x).
%
sortie=zeros(1,3);
leo=length(x);

a=((sum(y.*x)/leo)-(sum(y)/leo)*(sum(x)/leo))/((sum(x.*x)/leo)-(sum(x)/leo)^2);
b=(((sum(x.*x)/leo)*(sum(y)/leo))-((sum(x)/leo)*(sum(y.*x)/leo)))/((sum(x.*x)/leo)-(sum(x)/leo)^2);
er=sum((a*x+b-y).^2)/leo;

sortie=[a b er];




