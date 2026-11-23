function Bin(k, N)
    base = 2 .^(N-1:-1:0)
    b = floor.(k ./ base)
    s = mod.(b, 2)
    return s
end


function regresion(x,y)
    leo=length(x)
    a=((sum(y .* x)/leo)-(sum(y)/leo)*(sum(x)/leo))/((sum(x .* x)/leo)-(sum(x)/leo)^2)
    b=(((sum(x .* x)/leo)*(sum(y)/leo))-((sum(x)/leo)*(sum(y .* x)/leo)))/((sum(x .* x)/leo)-(sum(x)/leo)^2)
    er=sum((a*x .+ b- y) .^ 2)/leo;
    return [a b er]
end

#Parametros
using TickTock
using DelimitedFiles
using Plots

N = 6;
Ni = 100 * 2^N;
T = 300;
p = 0.8;
q = 0.3;
Na = 10;
B = 2 .^ (N - 1:-1:0)

# Esctructura de datos
C = zeros(Ni, T)
Datos = zeros(Na, 3)
x = zeros(N, T)    
fcom = zeros(1,T)
Cmax = 0

##La red aleatoria
using Random

K = rand(N, N)
M = K .< p
s = findall(sum(M, dims = 2) .== 0);
for k = 1:length(s)
    i = ceil(Int, N * rand())
    M[s[k][1], i] = 1;
end
K = rand(N, N)
S = -(K .< q) + (K .> q)
M = M .* S
a = 0

tick()
# El ciclo principal
for k = 1:Na                         
    a = (k-1)/Na            
    # Ciclo para cada condicion inicial.
    for ni = 1 : Ni                 
        th = zeros(N, T)
        x0 = rand(N,1)
        th0 = (x0 .> 0.5) .- (x0 .<= 0.5)
        x[: , 1] = x0
        th[: , 1] = th0
        C[ni ,1] = sum(((th0.+1)./2) .* B)
        # La orbita
        for t = 2:T
            th1 = M*th0
            th1 = (th1 .> 0.5) .- (th1 .<= 0.5)
            th1 = (th1 .+ 1) ./ 2
            x1 = a*x0 + (1 - a)*th1
            x[:, t] = x1
            x0 = x1
            th0 = (x0 .> 0.5).-(x0 .<= 0.5)
            th[:, t] = th0
            C[ni, t] = sum(((th0 .+ 1) ./ 2) .* B)
        end
    end
    # Ya se calculó la complejidad para cada condición inicial
    # Ahora calculamos la complejidad global del sistema.
    for t = 1:T
        s = size(unique(C[:, 1:t],dims=1))
        fcom[t] = s[1]
    end
    # Calculamos la aproximación sigmoidal a la complejidad,
    # que sale de la de la regresión ponderada.
    Cmax = maximum(fcom)
    Y = Cmax .- fcom
    Tau=findall(Cmax .- fcom .> 0)
    l=length(Tau)
    if l == 0 
        Datos[k, 1] = -32
        Datos[k, 3] = 0
    else 
        salida = regresion((1:l),log.(Y[1:l]))
        Datos[k, 1] = salida[1]
        Datos[k, 3] = salida[2]
    end
    Datos[k, 2] = Cmax;   
end    

tock()

writedlm( "DatosP01Q03.txt",  Datos, ',')


#Imagen 1 alpha
p1 = plot((0:Na-1) ./ Na, exp.(Datos[:, 1]),title="Alpha")
# Imagen 2 Cmax
p2 = plot((0:Na-1) ./ Na, Datos[:, 2],title="Cmax")

plot(p1,p2)