//*******************************
//IFMA - Curso de Engenharia Elétrica 
//Disciplina: Sistemas Elétricos
//Professor: HELTON DO NASCIMENTO ALVES
//
//André Penha Soares Silva 
//Matricula: 20212EE0013
//
//Antônio Dias Neto 
//Matricula: 20191EE0012
//
//Script para resolução de fluxo de potencia
//de um Sistema Elétrico de Potência
//pelo metodo de Gauss e Gauss-Seidel
// v08.0 17/01/2026
//*******************************

clear();
clc();
close();


global Zb ; //definindo Zb como glogal para ser editável via funcoes
Zb = []; //inicializando Zb vazia

global barras_existentes; //definindo barras_existentes como glogal para ser editável via funcoes
barras_existentes = []; //inicializando barras_existentes como vazia

//compilado dos dados vindos da leitura do arquivo 'dados_barras.txt'
global dados_numericos_ramos;
dados_numericos_ramos = [];

//compilado dos dados vindos da leitura do arquivo 'tipoBar_barras.txt'
global dados_numericos_barras;
dados_numericos_barras = [];


global mapeamento; //matriz que mapeia a barra fisica com sua posicao na matriz Zb
mapeamento = []; //inicializando mapeamento como vazia
//estrutura do mapemaento
//   Barra fisica | Posicao em Zb

//chute inicial de tensao.
//vai ser o valor de V da barra slack
global chute_inicial_tensao
chute_inicial_tensao = []

//chute inicial de angulo
//vai ser o valor de theta da barra slack
global chute_inicial_angulo
chute_inicial_angulo = []

global tb_jacobiano_numerico
tb_jacobiano_numerico = []

//vetor de funcoes
global F
F = [];


//tabela da incognitas que sao desconhecidas antes do fluxo
global tb_incognitas_valores;
tb_incognitas_valores = [];

//variavel auxiliar
global X_antigo;
X_antigo = [];

//variavel auxiliar
global X_novo;
X_novo = [];

//para os calculos de Pk e Qk apos rodar o fluxo
global tb_potencias;
tb_potencias = [];

printf('\n**********************************************************');
printf('\n Resolucao de Fluxo de Potencia pelo Gauss e Gauss-Seidel');
printf('\n**********************************************************');


//dados_barras.txt no formato:
// De:  Para:   Resistencia R(ohms)    Reatencia indutiva Xj(ohms):
//abre o arquivo dados_barras.txt no identificador fd
fd = mopen("dados_barras.txt", "r");

//grava no vetor dados_brutos_string as linhas lidos do arquivo texto
dados_brutos_string = mgetl(fd);
// fecha o identificador fd
mclose(fd);

//armazena em num_linhas o numero de linhas do vetor dados_brutos
//incluindo as linhas em branco
num_linhas = size(dados_brutos_string)(1,1);

//remove linhas vazias
//importante para evitar erros
j=1; //indice para a matriz dados_filtrados
for i = 1:num_linhas
    //testa se a linha está vazia
    if dados_brutos_string(i,1)<>""
       dados_filtrados_string(j, :) = dados_brutos_string(i,:);        
       j= j+1;
    end
end

//atualizando num_linhas
num_linhas = size(dados_filtrados_string)(1,1);

//matriz complexa dados_numericos_ramos com o formato:
// De:  Para:   Impedancia linha(R+Xj):
dados_numericos_ramos = zeros(num_linhas,3);

for i = 1:num_linhas
    quebras = tokens(dados_filtrados_string(i));

    //inserindo na matriz dados_numericos_ramos as barras De:
    s1 = quebras(1);
    s1 = strsubst(s1, " ", "");
    dados_numericos_ramos(i,1) = evstr(s1);

    //inserindo na matriz dados_numericos_ramos as barras Para:
    s2 = quebras(2);
    s2 = strsubst(s2, " ", "");
    dados_numericos_ramos(i,2) = evstr(s2);    

    //inserindo na matriz dados_numericos_ramos a impedancia das linhas:
    s3 = quebras(3);
    s3 = strsubst(s3, " ", "");
    s4 = quebras(4);
    s4 = strsubst(s4, " ", "");
    s5 = s3 +'+%i*'+s4;
    dados_numericos_ramos(i,3) = evstr(s5);    
end

/*
printf('\n+------------------------+');
printf('\n|  Barra de Referência   |');
printf('\n+------------------------+');
printf('\n|%11d             |', barra_referencia(1,1));
printf('\n+------------------------+');
*/

printf('\n+---------------------+');
printf('\n|   dados_barras.txt  |');
printf('\n+----------+----------+------------------------+');
printf('\n|   De:    |  Para:   |  Impedância da Linha:  |');
printf('\n+----------+----------+------------------------+');

for i=1:num_linhas 
    if imag(dados_numericos_ramos(i,3))<0 then
        printf('\n|%3d       |%3d       |  %8.3f%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    else
        printf('\n|%3d       |%3d       |  %8.3f+%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    end

end
printf('\n+----------+----------+------------------------+');
printf('\n');

//ordenacao de primeiro nivel na coluna De:
aux01 = 0; //variavel auxiliar 
for j=1:1:(size(dados_numericos_ramos)(1)-1)
    for i=1:1:(size(dados_numericos_ramos)(1)-1)
        if dados_numericos_ramos(i,1)>dados_numericos_ramos(i+1,1)
            aux01 = dados_numericos_ramos(i,:);
            dados_numericos_ramos(i,:) = dados_numericos_ramos(i+1,:);
            dados_numericos_ramos(i+1,:) = aux01;
        end    
    end
end

/*
//exibicao da ordenacao do 1o nivel de dados barra.txt
printf('\n+-------------------------------+');
printf('\n|   dados barra.txt  Ordenado N1|');
printf('\n+----------+----------+------------------------+');
printf('\n|   De:    |  Para:   |  Impedância da Linha:  |');
printf('\n+----------+----------+------------------------+');
for i=1:num_linhas 
    printf('\n|%3d       |%3d       |  %8.3f+%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
end
printf('\n+----------+----------+------------------------+');
printf('\n');
*/

//ordenacao de segundo nivel na coluna Para:
//identificando as faixas com o mesmo De:
inicio_faixa=1;
final_faixa=1;
for i=1:1:(size(dados_numericos_ramos)(1)-1)
    if dados_numericos_ramos(inicio_faixa,1)==dados_numericos_ramos(i+1,1)
        final_faixa =i+1;
        //ordenando somente entre inicio_faixa e final_faixa        
        aux01 = 0; //variavel auxiliar 
        for j=1:1:final_faixa-inicio_faixa
            for i=inicio_faixa:1:(final_faixa-1)
                if dados_numericos_ramos(i,2)>dados_numericos_ramos(i+1,2)
                    aux01 = dados_numericos_ramos(i,:);
                    dados_numericos_ramos(i,:) = dados_numericos_ramos(i+1,:);
                    dados_numericos_ramos(i+1,:) = aux01;
                end    
            end
        end
    end
    if dados_numericos_ramos(inicio_faixa,1)<>dados_numericos_ramos(i+1,1)
       inicio_faixa = i+1;
       final_faixa = i+1;
    end
end

//exibicao da ordenacao do 2o nivel de dados barra.txt
printf('\n+-----------------------------+');
printf('\n|  dados_barras.txt  Ordenado |');
printf('\n+----------+----------+-------+----------------+');
printf('\n|   De:    |  Para:   |  Impedância da Linha:  |');
printf('\n+----------+----------+------------------------+');

for i=1:num_linhas 
    if imag(dados_numericos_ramos(i,3))<0 then
        printf('\n|%3d       |%3d       |  %8.3f%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    else
        printf('\n|%3d       |%3d       |  %8.3f+%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    end        
end
printf('\n+----------+----------+------------------------+');
printf('\n');






//tipoBar_barras.txt no formato:
// indice_barra:    tipo_barra:    xxx:   yyy:
//onde:
//tipo de barra 0 (Vtheta-slack) valores xxx=V(modulo tensao) e yyy=theta(angulo da tensao) 
//tipo de barra 1 (PQ) valores xxx=Pk(potencia ativa) yyy:Qk(potencia reativa) 
//tipo de barra 2 (PV) valores xxx=Pk(potencia ativa) yyy:Vk
//
//abre o tipoBar_barras.txt no identificador fd_barras
fd_barras = mopen("tipoBar_barras.txt", "r");

//grava no vetor dados_brutos_string_barras as linhas lidos do arquivo texto
dados_brutos_string_barras = mgetl(fd_barras);
// fecha o identificador fd_barras
mclose(fd_barras);

//armazena em num_linhas_barras o numero de linhas do vetor dados_brutos_string_barras
//incluindo as linhas em branco
num_linhas_barras = size(dados_brutos_string_barras)(1,1);
dados_filtrados_string_barras = [];

//remove linhas vazias
//importante para evitar erros
j=1; //indice para a matriz dados_filtrados
for i = 1:num_linhas_barras
    //testa se a linha está vazia
    if dados_brutos_string_barras(i,1)<>""
       dados_filtrados_string_barras(j, :) = dados_brutos_string_barras(i,:);        
       j= j+1;
    end
end

//atualizando num_linhas
num_linhas_barras = size(dados_filtrados_string_barras)(1,1);

//matriz complexa dados_numericos_barras com o formato:
// indice_barra:  tipo_barra:  tensao(Vk):  angulo(theta):  Potencia_Ativa(Pk):  Potencia_reativa(Qk):)   
dados_numericos_barras = zeros(num_linhas_barras,6);

for i = 1:num_linhas_barras
    quebras = tokens(dados_filtrados_string_barras(i));

    //inserindo na matriz dados_numericos_barras o indice das barras
    s1 = quebras(1);
    s1 = strsubst(s1, " ", "");
    dados_numericos_barras(i,1) = strtod(s1);

    //inserindo na matriz dados_numericos_barras o tipo de barra:
    s2 = quebras(2);
    s2 = strsubst(s2, " ", "");
    dados_numericos_barras(i,2) = strtod(s2);    

    //inserindo na matriz dados_numericos_barras o xxx e yyy
    //que eh condicionado ao tipo de barra
    s3 = quebras(3);
    s3 = strsubst(s3, " ", "");
    s4 = quebras(4);
    s4 = strsubst(s4, " ", "");

    //para o caso de ser barra slack (Vtheta) o xxx eh Vk eh o yyy eh Theta
    if dados_numericos_barras(i,2)==0
        dados_numericos_barras(i,3) = strtod(s3);    
        dados_numericos_barras(i,4) = strtod(s4);            
        
        //carregando as variaveis dos chutes iniciais de tensao e angulo
        chute_inicial_tensao = dados_numericos_barras(i,3);
        chute_inicial_angulo = dados_numericos_barras(i,4);

        
    end
    //para o caso de ser barra PQ o xxx eh Pk eh o yyy eh Qk
    if dados_numericos_barras(i,2)==1
        dados_numericos_barras(i,5) = strtod(s3);    
        dados_numericos_barras(i,6) = strtod(s4);            
    end
    //para o caso de ser barra PV o xxx eh Pk eh o yyy eh Vk
    if dados_numericos_barras(i,2)==2
        dados_numericos_barras(i,5) = strtod(s3);    
        dados_numericos_barras(i,3) = strtod(s4);            
    end
end

//exibicao da tipo barras
printf('\n+-----------------------------+');
printf('\n|    tipoBar_barras.txt       |');
printf('\n+----------+------------+-------------+----------------+---------------------+-----------------------+');
printf('\n| Nº Barra | Tipo Barra | Tensao (Vk) | Angulo (theta) | Potencia Ativa (Pk) | Potencia Reativa (Qk) |');
printf('\n+----------+------------+-------------+----------------+---------------------+-----------------------+');

for i=1:num_linhas_barras 
    
    tipo_barra = [];
    tensao_barra = [];
    angulo_barra = [];
    pot_ativa_barra = [];
    pot_reativa_barra = [];
    
    //para o caso de ser barra slack (Vtheta) o xxx eh Vk eh o yyy eh Theta
    if dados_numericos_barras(i,2)==0 then
        tipo_barra = '     Vθ     ';
        tensao_barra = dados_numericos_barras(i,3);
        angulo_barra = dados_numericos_barras(i,4);
        pot_ativa_barra = '|         --          ';
        pot_reativa_barra = '|           --          |';
        printf('\n|%6.0f    |%s| %9.4f   | %9.4f      %s%s'    , dados_numericos_barras(i,1), tipo_barra, tensao_barra, angulo_barra, pot_ativa_barra, pot_reativa_barra);        
    end
    //para o caso de ser barra PQ o xxx eh Pk eh o yyy eh Qk
    if dados_numericos_barras(i,2)==1 then
        tipo_barra = '     PQ     ';   
        tensao_barra = '      --     |';
        angulo_barra = '       --       |';
        pot_ativa_barra = dados_numericos_barras(i,5);
        pot_reativa_barra = dados_numericos_barras(i,6);
        printf('\n|%6.0f    |%s|%s%s %13.4f       |%15.4f        |'    , dados_numericos_barras(i,1), tipo_barra, tensao_barra, angulo_barra, pot_ativa_barra, pot_reativa_barra);        
    end
    //para o caso de ser barra PV o xxx eh Pk eh o yyy eh Vk
    if dados_numericos_barras(i,2)==2 then
        tipo_barra = '     PV     ';    
        tensao_barra = dados_numericos_barras(i,3);
        angulo_barra = '       --       |';
        pot_ativa_barra = dados_numericos_barras(i,5);
        pot_reativa_barra = '|           --          |';
        printf('\n|%6.0f    |%s| %9.4f   |%s%14.4f       %s'    , dados_numericos_barras(i,1), tipo_barra, tensao_barra, angulo_barra, pot_ativa_barra, pot_reativa_barra);        
    end
end
printf('\n+----------+------------+-------------+----------------+---------------------+-----------------------+');
printf('\n');




//*********************************
//adaptacao dados_numericos_barras
//*********************************
//no arquivo 'tipoBar_barras.txt' os valores de P e Q sao trifasicos
//mas o fluxo eh monofosico, por isso, antes de entrar no fluxo
//eles sao dividos por 3
dados_numericos_barras (:,5)=dados_numericos_barras (:,5)/3
dados_numericos_barras (:,6)=dados_numericos_barras (:,6)/3
//trocado o sinal de P e Q das barras PQ
//pois sao potencia consumidas, e por isso recebem o sinal 
//contrario as potencias injetadas
for i=1:size(dados_numericos_barras)(1)
    if dados_numericos_barras(i,2)==1
       dados_numericos_barras(i,5)= dados_numericos_barras(i,5)*(-1);
       dados_numericos_barras(i,6)= dados_numericos_barras(i,6)*(-1);       
    end
end







//**************************
//calculo da matriz Y barra
//**************************
//vai ser uma matriz quadrada
//determinando a barra de maior indice
maior_de = max(dados_numericos_ramos(:, 1));
maior_para = max(dados_numericos_ramos(:, 2));

//tamanho matriz KxK
if maior_de>=maior_para
    K = maior_de;
else
    K = maior_para;
end

//criando matriz com zeros nas dimensões KxK
Ybarra = zeros (K,K);
//calculo admitancias mutuas Yij
for i=1:K
    for j=1:K
        //printf('\nY - %d %d',i,j)        
        for m=1:size(dados_numericos_ramos)(1)            
            if dados_numericos_ramos(m,1)==i & dados_numericos_ramos(m,2)==j
                Ybarra(i,j)=Ybarra(i,j)+(1/(dados_numericos_ramos(m,3)))*(-1);
                //printf('\nfoi igual m=%d i=%d j=%d Y%d%d %.3f+(%.3fj)',m,i,j,i,j,real(Ybarra(i,j)),imag(Ybarra(i,j)))
                Ybarra(j,i)=Ybarra(j,i)+(1/(dados_numericos_ramos(m,3)))*(-1);
                //printf('\nfoi igual m=%d i=%d j=%d Y%d%d %.3f+(%.3fj)',m,j,i,j,i,real(Ybarra(j,i)),imag(Ybarra(j,i)))
            end
        end
    end
end


//calculo admitancais proprias Yii
for i=1:K
    for m=1:size(dados_numericos_ramos)(1)                
        if dados_numericos_ramos(m,1)==i | dados_numericos_ramos(m,2)==i
            Ybarra(i,i) = Ybarra(i,i)+ (1/(dados_numericos_ramos(m,3)));    
        end
    end
    //printf('\nY%d%d = (%.3f)+(%.3f)j',i,i,real(Ybarra(i,i)),imag(Ybarra(i,i)) )
end


printf('\n+----------------+');
printf('\n|   Ybarra       |');
printf('\n+-------------=--+');

for i=1:K
    printf('\n')
    for j=1:K        
        if imag(Ybarra(i,j))>=0 
            printf('%10.4f+%.4fj',real(Ybarra(i,j)),imag(Ybarra(i,j)))                
        else
            printf('%10.4f%.4fj',real(Ybarra(i,j)),imag(Ybarra(i,j)))                
        end
    end
end
printf('\n')


//************************************************************
//resolucao do problema de fluxo de carga - metodo de Gauss
//************************************************************

N_iteracao_max=[]; //numero maximo de iteracoes
N_iteracao_max = 100;

//criterio de parada de iteracoes
erro = 0.0001;

//criando um vetor com as tensoes da iteracao anterior
vetor_tensoes_anteriores = zeros (size(dados_numericos_barras)(1),1);
//criando um vetor com as tensoes da iteracao corrente
vetor_tensoes_novas = zeros (size(dados_numericos_barras)(1),1);

//vetor que recebe os calculos de Q para as barras PV
//tem o tamanho de dados_numericos_barras, mas soh recebe
//valores no indices da barras PV. isso foi feito para simplificar a programacao
vetor_Q_pv = zeros (size(dados_numericos_barras)(1),1);

//inicializa vetor_tensoes_anteriores com os valores 
//dos chutes inicias nos modulos e angulos se a barra for PQ
//e preenchendo os angulos se a barra for PV
for i=1:size(vetor_tensoes_anteriores)(1)
    //se for Vtheta ou PQ
    if dados_numericos_barras(i,2)==0 | dados_numericos_barras(i,2)==1
        vetor_tensoes_anteriores(i,1) = cosd(chute_inicial_angulo)*chute_inicial_tensao + sind(chute_inicial_angulo)*chute_inicial_tensao*%i;
    end
    //se for PV (soh usa o chute do angulo, ja o modulo da tensao eh usado dos dados de entrada)
    if dados_numericos_barras(i,2)==2
        vetor_tensoes_anteriores(i,1) = cosd(chute_inicial_angulo)*dados_numericos_barras(i,3) + sind(chute_inicial_angulo)*dados_numericos_barras(i,3)*%i;
    end
end

//precisa inicializar assim, pois com vetor_tensoes_novas zerada geraria uns problemas
vetor_tensoes_novas = vetor_tensoes_anteriores;

for j=1:N_iteracao_max
    for i=1:size(dados_numericos_barras)(1)
        //para o caso de ser barra PQ
        if dados_numericos_barras(i,2)==1
            somatorio = 0;
            for k=1:size(dados_numericos_barras)(1) 
                if i<>k
                    somatorio = somatorio + Ybarra(i,k)*vetor_tensoes_anteriores(k);
                end
            end    
            vetor_tensoes_novas(i) = (1/Ybarra(i,i))*(( (dados_numericos_barras(i,5)-(dados_numericos_barras(i,6))*%i) /conj(vetor_tensoes_anteriores(i))   )-somatorio);    
        end 
        
       //para o caso de ser barra PV
        if dados_numericos_barras(i,2)==2
            somatorio_Q = 0;
            for k=1:size(dados_numericos_barras)(1) 
                    somatorio_Q = somatorio_Q + Ybarra(i,k)*vetor_tensoes_anteriores(k);
            end    
            vetor_Q_pv(i,1) = (-1)*imag(conj(vetor_tensoes_anteriores(i))*somatorio_Q);   

            somatorio = 0;
            for k=1:size(dados_numericos_barras)(1) 
                if i<>k
                    somatorio = somatorio + Ybarra(i,k)*vetor_tensoes_anteriores(k);
                end
            end   
            vetor_tensoes_novas(i) = (1/Ybarra(i,i))*((  (dados_numericos_barras(i,5)-(vetor_Q_pv(i,1)*%i))   /conj(vetor_tensoes_anteriores(i))   )-somatorio);    
            
            //racionalizando o valor de tensao, pois em barras PV soh se usa o angulo do processo iterativo
            //o modulo da tensao permanece o mesmo dos dados iniciais
            //angulo em graus que vai preservar do processo iterativo
            angulo_preservado = (atan(imag(vetor_tensoes_novas(i)),real(vetor_tensoes_novas(i))))*180/%pi;    
            vetor_tensoes_novas(i) = dados_numericos_barras(i,3)*cosd(angulo_preservado)+dados_numericos_barras(i,3)*sind(angulo_preservado)*%i;
        end 
    end

    //printf('\ndiferencas');
    a=max(abs(vetor_tensoes_novas-vetor_tensoes_anteriores));
    //disp(a)
    if a<erro; //interrompe o laço for se a tolerancia for atingida
        vetor_tensoes_anteriores = vetor_tensoes_novas;
        break
    end
    vetor_tensoes_anteriores = vetor_tensoes_novas;
    //printf('\nnumero interacao j=%d\n',j)
    //disp(vetor_tensoes_anteriores);
end

if j>=N_iteracao_max then
    printf('\n********************************');
    printf('\nATENCAO: numero maximo de iteracoes foi atingido.\nProvavel falta de convergencia')
    printf('\n********************************');
end
num_iteracoes = j;

//calculo potencias ativas e reativas finais
Q_final = [];
Q_final = zeros(size(dados_numericos_barras)(1),1)
P_final = [];
P_final = zeros(size(dados_numericos_barras)(1),1)
for i=1:size(dados_numericos_barras)(1)
    somatorio_Q = 0;
    for k=1:size(dados_numericos_barras)(1) 
        somatorio_Q = somatorio_Q + Ybarra(i,k)*vetor_tensoes_novas(k);
    end    
    Q_final(i,1) = (-1)*imag(conj(vetor_tensoes_novas(i))*somatorio_Q);   
    somatorio_P = somatorio_Q;
    P_final(i,1) = real(conj(vetor_tensoes_novas(i))*somatorio_P);   
    P_final(i,1) = P_final(i,1);
end
//disp(Q_final)
//disp(P_final)


printf('\n+--------------------------------------+');
printf('\n|  Resultados - Metodo de Gauss        |');
printf('\n+----------+-------------------+-------+---------+-----------------+-----------------+');
printf('\n|   Barra  |   Módulo Tensao   | Angulo (graus)  | Pot. Ativa (P)  | Pot. Reativa(Q) |');
printf('\n+----------+-------------------+-----------------+-----------------+-----------------+');
    
    
for i=1:size(dados_numericos_barras)(1)
        
    barra = 0;
    modulo_tensao = 0;
    angulo_graus =0;
    pot_ativa=0;
    pot_reativa=0;
                        
    barra = dados_numericos_barras(i,1);
    modulo_tensao = abs(vetor_tensoes_novas(i,1))
    angulo_graus = (atan(imag(vetor_tensoes_novas(i,1)),real(vetor_tensoes_novas(i,1))))*180/%pi;
    pot_ativa = P_final(i)
    pot_reativa = Q_final(i)    
        
    printf('\n|%5d     |%15.8f    |%15.8f  |%15.8f  |%15.8f  |', barra, modulo_tensao ,angulo_graus , pot_ativa, pot_reativa);        
end
printf('\n+----------+-------------------+-----------------+-----------------+-----------------+');
printf('\nIteracoes:%d',num_iteracoes);
printf('\nErro: %f',erro);
printf('\n');





//******************************************************************
//resolucao do problema de fluxo de carga - metodo de Gauss Seidel
//******************************************************************

N_iteracao_max=[]; //numero maximo de iteracoes
N_iteracao_max = 100;

//criterio de parada de iteracoes
erro = 0.0001;

//criando um vetor com as tensoes da iteracao anterior
vetor_tensoes_anteriores = zeros (size(dados_numericos_barras)(1),1);
//criando um vetor com as tensoes da iteracao corrente
vetor_tensoes_novas = zeros (size(dados_numericos_barras)(1),1);

//vetor que recebe os calculos de Q para as barras PV
//tem o tamanho de dados_numericos_barras, mas soh recebe
//valores no indices da barras PV. isso foi feito para simplificar a programacao
vetor_Q_pv = zeros (size(dados_numericos_barras)(1),1);

//inicializa vetor_tensoes_anteriores com os valores 
//dos chutes inicias nos modulos e angulos se a barra for PQ
//e preenchendo os angulos se a barra for PV
for i=1:size(vetor_tensoes_anteriores)(1)
    //se for Vtheta ou PQ
    if dados_numericos_barras(i,2)==0 | dados_numericos_barras(i,2)==1
        vetor_tensoes_anteriores(i,1) = cosd(chute_inicial_angulo)*chute_inicial_tensao + sind(chute_inicial_angulo)*chute_inicial_tensao*%i;
    end
    //se for PV (soh usa o chute do angulo, ja o modulo da tensao eh usado dos dados de entrada)
    if dados_numericos_barras(i,2)==2
        vetor_tensoes_anteriores(i,1) = cosd(chute_inicial_angulo)*dados_numericos_barras(i,3) + sind(chute_inicial_angulo)*dados_numericos_barras(i,3)*%i;
    end
end

//precisa inicializar assim, pois com vetor_tensoes_novas zerada geraria uns problemas
vetor_tensoes_novas = vetor_tensoes_anteriores;

for j=1:N_iteracao_max
    for i=1:size(dados_numericos_barras)(1)
        //para o caso de ser barra PQ
        if dados_numericos_barras(i,2)==1
            somatorio = 0;
            for k=1:size(dados_numericos_barras)(1) 
                if i<>k
                    somatorio = somatorio + Ybarra(i,k)*vetor_tensoes_novas(k);
                end
            end    
            vetor_tensoes_novas(i) = (1/Ybarra(i,i))*(( (dados_numericos_barras(i,5)-(dados_numericos_barras(i,6))*%i) /conj(vetor_tensoes_novas(i))   )-somatorio);    
        end 
        
       //para o caso de ser barra PV
        if dados_numericos_barras(i,2)==2
            somatorio_Q = 0;
            for k=1:size(dados_numericos_barras)(1) 
                    somatorio_Q = somatorio_Q + Ybarra(i,k)*vetor_tensoes_novas(k);
            end    
            vetor_Q_pv(i,1) = (-1)*imag(conj(vetor_tensoes_novas(i))*somatorio_Q);   

            somatorio = 0;
            for k=1:size(dados_numericos_barras)(1) 
                if i<>k
                    somatorio = somatorio + Ybarra(i,k)*vetor_tensoes_novas(k);
                end
            end   
            vetor_tensoes_novas(i) = (1/Ybarra(i,i))*((  (dados_numericos_barras(i,5)-(vetor_Q_pv(i,1)*%i))   /conj(vetor_tensoes_novas(i))   )-somatorio);    
            
            //racionalizando o valor de tensao, pois em barras PV soh se usa o angulo do processo iterativo
            //o modulo da tensao permanece o mesmo dos dados iniciais
            //angulo em graus que vai preservar do processo iterativo
            angulo_preservado = (atan(imag(vetor_tensoes_novas(i)),real(vetor_tensoes_novas(i))))*180/%pi;    
            vetor_tensoes_novas(i) = dados_numericos_barras(i,3)*cosd(angulo_preservado)+dados_numericos_barras(i,3)*sind(angulo_preservado)*%i;
        end 
    end

    //printf('\ndiferencas');
    a=max(abs(vetor_tensoes_novas-vetor_tensoes_anteriores));
    //disp(a)
    if a<erro; //interrompe o laço for se a tolerancia for atingida
        vetor_tensoes_anteriores = vetor_tensoes_novas;
        break
    end
    vetor_tensoes_anteriores = vetor_tensoes_novas;
    //printf('\nnumero interacao j=%d\n',j)
    //disp(vetor_tensoes_anteriores);
end

if j>=N_iteracao_max then
    printf('\n********************************');
    printf('\nATENCAO: numero maximo de iteracoes foi atingido.\nProvavel falta de convergencia')
    printf('\n********************************');
end
num_iteracoes = j;

//calculo potencias ativas e reativas finais
Q_final = [];
Q_final = zeros(size(dados_numericos_barras)(1),1)
P_final = [];
P_final = zeros(size(dados_numericos_barras)(1),1)
for i=1:size(dados_numericos_barras)(1)
    somatorio_Q = 0;
    for k=1:size(dados_numericos_barras)(1) 
        somatorio_Q = somatorio_Q + Ybarra(i,k)*vetor_tensoes_novas(k);
    end    
    Q_final(i,1) = (-1)*imag(conj(vetor_tensoes_novas(i))*somatorio_Q);   
    somatorio_P = somatorio_Q;
    P_final(i,1) = real(conj(vetor_tensoes_novas(i))*somatorio_P);   
    P_final(i,1) = P_final(i,1);
end
//disp(Q_final)
//disp(P_final)


printf('\n+--------------------------------------+');
printf('\n|  Resultados - Metodo de Gauss Seidel |');
printf('\n+----------+-------------------+-------+---------+-----------------+-----------------+');
printf('\n|   Barra  |   Módulo Tensao   | Angulo (graus)  | Pot. Ativa (P)  | Pot. Reativa(Q) |');
printf('\n+----------+-------------------+-----------------+-----------------+-----------------+');
    
    
for i=1:size(dados_numericos_barras)(1)
        
    barra = 0;
    modulo_tensao = 0;
    angulo_graus =0;
    pot_ativa=0;
    pot_reativa=0;
                        
    barra = dados_numericos_barras(i,1);
    modulo_tensao = abs(vetor_tensoes_novas(i,1))
    angulo_graus = (atan(imag(vetor_tensoes_novas(i,1)),real(vetor_tensoes_novas(i,1))))*180/%pi;
    pot_ativa = P_final(i)
    pot_reativa = Q_final(i)    
        
    printf('\n|%5d     |%15.8f    |%15.8f  |%15.8f  |%15.8f  |', barra, modulo_tensao ,angulo_graus , pot_ativa, pot_reativa);        
end
printf('\n+----------+-------------------+-----------------+-----------------+-----------------+');
printf('\nIteracoes:%d',num_iteracoes);
printf('\nErro: %f',erro);
printf('\n');





