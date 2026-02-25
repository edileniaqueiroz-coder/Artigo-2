# Pacotes
library(ggplot2)
library(tidyverse)

# Carregar o banco de dados DadosAplicacaoArtigo.RData
load("C:/Users/DadosAplicacaoArtigo.RData")

#==========================================================================
# Análise descritiva ------------------------------------------------------
#==========================================================================
## Representação Gráfica dos dados ----
FS =  ggplot(data = dados,mapping = aes(x = t, y = factor(S) )) +
  geom_point(aes(x = t, y = factor(S), color = factor(X) )) +
  geom_vline(xintercept = 300,linetype=2)+
  labs(
    x = "Test time (hours)",
    y = "Battery",
    colour = "Acceleration level",
  ) +  
  scale_color_manual(
    limits = c("1", "3", "5"),
    labels = c("Low", "Medium", "High"),
    values = c("#1F77B4", "#FF7F0E", "#2CA02C")  
  ) +
  theme(legend.position = "bottom");FS

#  ggsave(filename ="1_RepDados.pdf", plot = FS,width=6,height=5, dpi=600)


## Número médio observado de falhas ----
dados <- dados %>%
  group_by(S) %>%   
  mutate(Nt = row_number()) %>%   
  ungroup()   


## Número médio observado de falhas ----
dadosn <- dados %>%
  group_by(S) %>%   
  mutate(Nt = row_number()) %>%   
  ungroup() %>%  
  group_by(S) %>%   
  summarise(across(everything(), last), Nt = max(Nt)) %>%  
  mutate(C = 0) %>%  
  bind_rows(dados %>% mutate(C = 1)) %>%   
  arrange(S, Nt)   


library(reda)
MCF =  mcf(Recur(time = t,id = S, event = C)~X, data = dadosn)
plot(MCF, conf.int = TRUE)

MCF_t = data.frame(t = MCF@MCF$time, MCF = MCF@MCF$MCF,X = MCF@MCF$X)
dadosSimulado = data.frame(dados %>% arrange(X,t) ,MCF_t)

## Plot da acúmulo de falhas, N(t), versus o tempo e MCF----
Nt_ACF = ggplot(data = dadosSimulado, mapping = aes(x = t,y = Nt))+
  geom_step( aes(x = t, y = Nt, color = factor(X),group = factor(S)),alpha =0.3) +
  geom_step(mapping = aes(x =  t.1, y = MCF, color = factor(X)),size = 1.4) +
  labs(
    x = "Test time (hours)",
    y = "N(t)",
    colour = "Acceleration level",
  ) +  
    scale_color_manual(
      limits = c("1", "3", "5"),
      labels = c("Low", "Medium", "High"),
      values = c("#1F77B4", "#FF7F0E", "#2CA02C") 
    ) +
  theme(legend.position = "bottom"); Nt_ACF

#ggsave(filename ="2.Acumulo.Acumulo.médio.falhas.pdf", plot = Nt_ACF, width=5, height=6, dpi=600)


#==========================================================================
# Ajuste dos modelos ------------------------------------------------------
#==========================================================================
funcoes = function(ace,mod,fra,rel){
  # DEFININDO O FATOR DE ACELERACAO
  # ---
  if ( rel=='exponencial' ) {
    fatorAce <- function(x,b1){ exp( b1*x ) }
  } else
    if ( rel=='potencia' ) {
      fatorAce <- function(x,b1){ x**b1  }
    } else
      if ( rel=='arrhenius' ) {
        fatorAce <- function(x,b1){ exp( -b1/x ) }
      } else
        if ( rel=='eyring' ) {
          fatorAce <- function(x,b1){ aux=1/x; aux*exp( -b1*aux ) }
        }
  
  # DEFININDO lambda00 e Lambda00 (de acordo com a intensidade)
  if ( mod=='PLP' ) {
    lambda00 <- function(t, gamma, kappa, modeloBase) { (kappa/gamma) * (t/gamma)^(kappa-1) }
    Lambda00 <- function(t, gamma, kappa, modeloBase) { (t/gamma)^kappa }
  } else 
    if ( mod=='Linear' ) {
      lambda00 <- function(t, gamma, kappa, modeloBase) { (gamma*t+1)*kappa }
      Lambda00 <- function(t, gamma, kappa, modeloBase) { (1/2*gamma*t+1)*(kappa*t) }
    } else 
      if ( mod=='Log-Linear' ) {
        lambda00 <- function(t, gamma, kappa, modeloBase) { exp(kappa+gamma*t) }
        Lambda00 <- function(t, gamma, kappa, modeloBase) { ( exp(gamma*t+kappa)-exp(kappa) )/gamma }
      }
  
  # DEFININDO lambda01 e Lambda01 (de acordo com a fragilidade)
  # ---
  if ( fra=='-' ) {
    lambda01 <- function(t, gamma, kappa, alpha){
      l0 = lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
      return(l0)
    }
    Lambda01 <- function(t,gamma,kappa,alpha){
      L0 = Lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
      return(L0)
    }
  } else 
    if ( fra=='GA' ) { 
      lambda01 <- function(t,gamma,kappa,alpha){
        l0 = lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
        L0 = Lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
        
        return( l0/(1+alpha*L0) )
      }
      Lambda01 <- function(t,gamma,kappa,alpha){
        l0 = lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
        L0 = Lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
        
        return( 1/alpha * log( 1 + alpha*L0 ) )
      }
    } else 
      if ( fra=='LP' ) {
        lambda01 <- function(t,gamma,kappa,alpha){
          l0 = lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
          L0 = Lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
          
          aux = alpha*(alpha+4); theta = 2*(alpha+2)/aux; c = 4/aux
          return( -l0*( 1/(L0+theta+c) - (c+1)/(L0+theta) ) ) 
        }
        Lambda01 <- function(t,gamma,kappa,alpha){
          l0 = lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
          L0 = Lambda00(t=t, gamma=gamma, kappa=kappa, modeloBase=mod)
          
          aux = alpha*(alpha+4); theta = 2*(alpha+2)/aux; c = 4/aux
          return( -log(L0+theta+c) + log(theta+c) - (c+1)*log(theta) + (c+1)*log(L0+theta) )
        }
      }
  
  # DEFININDO lambda02 e Lambda02 (de acordo com a aceleracao)
  # ---
  if ( ace ) {
    lambda02 <- function(t,x,gamma,kappa,alpha,b1){ 
      fa = fatorAce(x,b1)
      return( fa*lambda01(fa*t,gamma,kappa,alpha) )
    }
    Lambda02 <- function(t,x,gamma,kappa,alpha,b1){ 
      fa = fatorAce(x,b1)
      return( Lambda01(fa*t,gamma,kappa,alpha) )
    }
  } else {
    lambda02 <- function(t,x=NULL,gamma,kappa,alpha,b1=NULL){ 
      return( lambda01(t,gamma,kappa,alpha) )
    }
    Lambda02 <- function(t,x=NULL,gamma,kappa,alpha,b1=NULL){ 
      return( Lambda01(t,gamma,kappa,alpha) )
    }
  }
  
  # RETORNA FUNCOES DEFINIDAS
  # ---
  return( tibble(lambda=list(lambda02), Lambda=list(Lambda02), FA=list(fatorAce)) )
}



logLik <- function(par, dados, tau, lambdaP, LambdaP, ...) {
 # browser()
  niveisX = c(1, 3, 5)  
  b1 = par[1]
  gamma = par[2]
  kappa = par[3]
  alpha = par[4]
  
  x = model.matrix(~X+S, data=dados) %>% as_tibble() %>% pull(X)
  x.sis = model.matrix(~X+S, data=dados) %>% unique() %>% as_tibble() %>% pull(X)
  t = dados$t
  tau = dados %>% group_by(S) %>% summarise(t=max(t)) %>% pull(t)
  
  lambdaAux = lambdaP(t=t, x=x, gamma=gamma, kappa=kappa, alpha=alpha, b1=b1)
  LambdaAux = LambdaP(t=tau, x=x.sis, gamma=gamma, kappa=kappa, alpha=alpha, b1=b1)
  
  logLambdaAux = as.numeric(log(lambdaAux))
  logRAux = -as.numeric(LambdaAux)
  
  ll = sum(logLambdaAux, na.rm=TRUE) + sum(logRAux, na.rm=TRUE)
  
  if (!is.finite(ll) | is.na(ll)) { ll = -1e50 }
  return(-ll)
}

# Com fragilidade GAMA ----------------------------------------------------

# Definir as relações 
relacoes <- c("exponencial",  "arrhenius", "eyring","potencia")

# Inicializar uma lista para armazenar os resultados
M2 <- list()

# Loop para ajustar cada modelo
for (rel in relacoes) {
  # Criar as funções com base na relação atual
  funcoes_definidas <- funcoes(ace = TRUE, mod = "PLP", fra = "GA", rel = rel)
  lambdaP <- funcoes_definidas$lambda[[1]]
  LambdaP <- funcoes_definidas$Lambda[[1]]
  # Ajustar o modelo
  mod <- optim(
    fn      = logLik,
    par     = c(3,4, 5.31,0.2),
    hessian = TRUE,
    method  = 'L-BFGS-B',
    dados   = dados,
    tau     = tau,
    lambdaP = lambdaP,
    LambdaP = LambdaP,
    lower       = rep(1e-5,4),
    upper       = rep(Inf,4),
    control = list(fnscale = 1, parscale = c(1, 1, 1, 1e-1))
  )
  
  # Armazenar o resultado
  M2[[rel]] <- mod
}

M2

## RESUMMO dos MODELOS Com fragilidade Gamma--------------------------------------------------------
res1 = rbind(
  tibble( 
    Modelo = "Exponencial",
    parametro = c("beta_1","gamma","kappa","alpha"),
    es = M2[[1]]$par,
    se = sqrt(diag(MASS::ginv(M2[[1]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  ),
  tibble(
    Modelo = 'Arrhenius',
    parametro = c("beta_1","gamma","kappa","alpha"),
    es = M2[[2]]$par,
    se = sqrt(diag(MASS::ginv(M2[[2]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  ),
  tibble(
    Modelo = 'eyring',
    parametro = c("beta_1","gamma","kappa","alpha"),
    es = M2[[3]]$par,
    se = sqrt(diag(MASS::ginv(M2[[3]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  ),
  tibble(
    Modelo = 'Potência',
    parametro = c("beta_1","gamma","kappa","alpha"),
    es = M2[[4]]$par,
    se = sqrt(diag(MASS::ginv(M2[[4]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  )
);res1


# Sem FRAGILIDADE ---------------------------------------------------------

# Definir as relações 
relacoes <- c("exponencial",  "arrhenius", "eyring","potencia")

# Inicializar uma lista para armazenar os resultados
M1 <- list()

# Loop para ajustar cada modelo
for (rel in relacoes) {
  funcoes_definidas <- funcoes(ace = TRUE, mod = "PLP", fra = "-", rel = rel)
  lambdaP <- funcoes_definidas$lambda[[1]]
  LambdaP <- funcoes_definidas$Lambda[[1]]
  
  # Ajustar o modelo
  mod <- optim(
    fn      = logLik,
    par     = c(1,1,1),
    hessian = TRUE,
    method  =  "L-BFGS-B",
    dados   = dados,
    tau     = tau,
    lambdaP = lambdaP,
    LambdaP = LambdaP,
    lower       = rep(1e-5,3),
    upper       = rep(Inf,3),
    control = list(fnscale = 1, parscale = c(1, 1, 1))
  );mod
  
  # Armazenar o resultado
  M1[[rel]] <- mod
}

M1

## RESUMMO dos MODELOS sem fragilidade --------------------------------------------------------
res2 = rbind(
  tibble( 
    Modelo = "Exponencial",
    parametro = c("beta_1","gamma","kappa"),
    es = M1[[1]]$par,
    se = sqrt(diag(MASS::ginv(M1[[1]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  ),
  tibble(
    Modelo = 'Arrhenius',
    parametro = c("beta_1","gamma","kappa"),
    es = M1[[2]]$par,
    se = sqrt(diag(MASS::ginv(M1[[2]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  ),
  tibble(
    Modelo = 'eyring',
    parametro = c("beta_1","gamma","kappa"),
    es = M1[[3]]$par,
    se = sqrt(diag(MASS::ginv(M1[[3]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  ),
  tibble(
    Modelo = 'Potência',
    parametro = c("beta_1","gamma","kappa"),
    es = M1[[4]]$par,
    se = sqrt(diag(MASS::ginv(M1[[4]]$hessian))),
    li = es-qnorm(0.975)*se,
    ls = es+qnorm(0.975)*se
  )
);res2

xtable::xtable(res2,digits = 4)




# Critérios seleção de modelo---------------------------------
n = length(dados$t) 


selec = tibble(Fragilidade = c("Sem fragilidade",
                               "",
                               "",
                               "",
                               "Fragilidade Gamma",
                               "",
                               "",
                               ""
),
Modelo = c("Exponencial","Arrhenius","Eyring","Potência",
           "Exponencial","Arrhenius","Eyring","Potência"
),
AIC = c(2*M1[[1]]$value + 2*length(M1[[1]]$par), #AIC = -2*l_hat + 2*p
        2*M1[[2]]$value + 2*length(M1[[2]]$par),
        2*M1[[3]]$value + 2*length(M1[[3]]$par),
        2*M1[[4]]$value + 2*length(M1[[4]]$par),
        2*M2[[1]]$value + 2*length(M2[[1]]$par),
        2*M2[[2]]$value + 2*length(M2[[2]]$par),
        2*M2[[3]]$value + 2*length(M2[[3]]$par),
        2*M2[[4]]$value + 2*length(M2[[4]]$par)
),
BIC = c(2*M1[[1]]$value + log(n)*length(M1[[1]]$par),
        2*M1[[2]]$value + log(n)*length(M1[[2]]$par),
        2*M1[[3]]$value + log(n)*length(M1[[3]]$par),
        2*M1[[4]]$value + log(n)*length(M1[[4]]$par),
        2*M2[[1]]$value + log(n)*length(M2[[1]]$par),
        2*M2[[2]]$value + log(n)*length(M2[[2]]$par),
        2*M2[[3]]$value + log(n)*length(M2[[3]]$par),
        2*M2[[4]]$value + log(n)*length(M2[[4]]$par)
)) %>% mutate(
  AICc = c(AIC[1] + (2*length(M1[[1]]$par))^2/(-n-length(M1[[1]]$par)-1),
           AIC[2] + (2*length(M1[[2]]$par))^2/(-n-length(M1[[2]]$par)-1),
           AIC[3] + (2*length(M1[[3]]$par))^2/(-n-length(M1[[3]]$par)-1),
           AIC[4] + (2*length(M1[[4]]$par))^2/(-n-length(M1[[4]]$par)-1),
           AIC[5] + (2*length(M2[[1]]$par))^2/(-n-length(M2[[1]]$par)-1),
           AIC[6] + (2*length(M2[[2]]$par))^2/(-n-length(M2[[2]]$par)-1),
           AIC[7] + (2*length(M2[[3]]$par))^2/(-n-length(M2[[3]]$par)-1),
           AIC[8]+ (2*length(M2[[4]]$par))^2/(-n-length(M2[[4]]$par)-1)

  )
)

selec

# -------------------------------------------------------------------------
# Gráficos  estimados -----------------------------------------------------
# -------------------------------------------------------------------------

# 1) Intensidade acumulda (Média do acumulo de falhas) ---------------------------
Lambda_aj <- function(dados,par,acelerado, fragilidade, relacao){
  kappa = par[3]
  gamma = par[2]
  
  funcoes_definidas = funcoes(ace = acelerado, mod = "PLP", fra = fragilidade, rel = relacao)$FA[[1]]
  
  t=dados$t
  
  if ( fragilidade!='-' ) {

        alpha = par[4]
    if ( acelerado ) { 
      beta = par[1]
      Xm = model.matrix(~X+S, data=dados) %>% as_tibble()
      Xm = Xm %>% mutate(fa = funcoes_definidas(x = X,b1 = beta[1] )) #FA(v=X, a1=beta[1], relacao=relacao)) # 
      fa = Xm %>% pull(fa)
      fa.sis = Xm %>% unique() %>% pull(fa)
    }
  } else {
    if ( acelerado ) { 
      beta = par[1] 
      Xm = model.matrix(~X+S, data=dados) %>% as_tibble()
      Xm = Xm %>% mutate(fa = funcoes_definidas(x = X,b1 = beta[1] )) # 
      fa = Xm %>% pull(fa)
      fa.sis = Xm %>% unique() %>% pull(fa)
    }
  }
  
  
  if(fragilidade=="-"){
    b1    = par[1]
    return( ( fa *t/gamma)^kappa)
  }else
    if(fragilidade == "GA"){
      alpha = par[4]
      b1    = par[1]
      L0    = ( fa *t/gamma)^kappa
      return( 1/alpha * log( 1 + alpha*L0 ) )
    } 
}


sem.fragilidade <- dadosSimulado %>% mutate(
  Exponential = Lambda_aj(dados = dadosSimulado ,par=M1[[1]]$par,acelerado=T, fragilidade="-", relacao='exponencial'),
  Arrhenius   = Lambda_aj(dados = dadosSimulado ,par=M1[[2]]$par,acelerado=T, fragilidade="-", relacao='arrhenius'),
  Eyring      = Lambda_aj(dados = dadosSimulado ,par=M1[[3]]$par,acelerado=T, fragilidade="-", relacao='eyring'),
  `Power`     = Lambda_aj(dados = dadosSimulado ,par=M1[[4]]$par,acelerado=T, fragilidade="-", relacao='potencia')
)%>%
  gather(key = "Modelo",value = "L", "Exponential", "Arrhenius", "Eyring", `Power`) %>%
  mutate(Fragilidade = "Without frailty")



fragilidade.gamma <- dadosSimulado %>%
  mutate(
    Exponential = Lambda_aj(dados =dadosSimulado ,par=M2[[1]]$par,acelerado=T, fragilidade="GA", relacao='exponencial'),
    Arrhenius   = Lambda_aj(dados =dadosSimulado ,par=M2[[2]]$par,acelerado=T, fragilidade="GA", relacao='arrhenius'),
    Eyring      = Lambda_aj(dados =dadosSimulado ,par=M2[[3]]$par,acelerado=T, fragilidade="GA", relacao='eyring'),
    `Power`     = Lambda_aj(dados =dadosSimulado ,par=M2[[4]]$par,acelerado=T, fragilidade="GA", relacao='potencia')
  ) %>% 
  gather(key = "Modelo",value = "L", "Exponential", "Arrhenius", "Eyring", `Power`) %>% 
  mutate(Fragilidade = "Gamma frailty")



dadosSimuladoexp <- bind_rows(sem.fragilidade,fragilidade.gamma) 



g.L = dadosSimuladoexp  %>% 
  ggplot() +
  geom_step( aes(x = t, y = Nt, color = factor(X), group = factor(S)),alpha=0.1)+
  geom_line(aes(x=t,y=L,color=as.factor(X)))+
  facet_grid(Fragilidade~Modelo)+
  labs(
    x = "Test time (hours)",
    y = "Estimated Average Cumulative Function",
    colour = "Acceleration level"
  ) + scale_color_discrete(
    limits = c("1", "3","5"),
    labels = c("Low", "Medium", "High")
  )  + theme(legend.position = "bottom"
  ) +   scale_color_manual(
    limits = c("1", "3", "5"),
    labels = c("Low", "Medium", "High"),
    values = c("#1F77B4", "#FF7F0E", "#2CA02C") 
  ) ;g.L

#ggsave(filename ="7.1_Estimated_MCF.Geral.pdf", plot = g.L,width=5,height=6, dpi=600)

# Número médio observado de falhas versus estimado ----
g2 = dadosSimuladoexp %>%  ggplot(aes(x = L,y = MCF#,color = factor(X)
                                    )) +
  geom_point( aes(x = L, y = MCF),size =0.5) +
  facet_grid(Fragilidade~Modelo,shrink = F)+
  labs(
    x = "Estimated Average Cumulative Function ",
    y = "Empirical mean cumulative function",
    colour = "Acceleration level") + 
  theme(legend.position = "bottom"
  )+xlim(0,150);g2

#ggsave(filename ="8.1_N.médio.observado.falhas.versus.estimado.Geral.pdf", plot = g2,width=4,height=5, dpi=600)  

# -------------------------------------------------------------------------
# Confiabilidade para o próximo tempo de falha ----------------------------
# -------------------------------------------------------------------------
# previsão para  póximas falhas.


# Filtrando os utimos tempo de  falha para cada sistema
dado <- dadosSimulado[,1:3] %>% group_by(S) %>% filter(t == max(t)) %>% 
  ungroup  %>% mutate(Sistema = "Battery") %>% arrange(S) 

dado <- dado %>% mutate(dado %>% unite(col='B', c('Sistema', 'S'), sep=' ') %>% select(B)) %>% 
  mutate(B = factor(B, levels = paste0("Battery ", 1:30)))

# Dados para previsão
dadost <-  tibble(
  `t_n+1`= seq(0,200, l=100) 
) %>% mutate(X = list(c(1,3,5))) %>% 
  unnest(cols=X)


# Juntando os dados acima
dadosjuntos <- left_join(dadost, dado, by = "X") %>% mutate(t_total = max(t)) 

dadosjun <- dadosjuntos%>%  filter(X==1)

max(dadosjuntos$t)
min(dadosjuntos$t)
table(round(dadosjuntos$t,0))


# Função predição da coniabilidade por sistema
R.prev.G.P <- function(par, dados){
  b1    = par[1]
  gamma = par[2]
  kappa = par[3]
  alpha = par[4]
  
  
  `t_n+1` = dados$`t_n+1` 
  tn = dados$t 
  X = dados$X
  
  fa = exp( -b1/X )
  L0    = ( fa *(`t_n+1`+tn)/gamma)^kappa
  L0tn  = ( (fa*tn)/gamma)^kappa
  return( exp(    (1/alpha * log( 1 + alpha*L0tn )) - 
                    (1/alpha * log( 1 + alpha*L0 ))
  ) 
  )
  
}

R.prev.G.P_total <- function(par, dados){
  b1    = par[1]
  gamma = par[2]
  kappa = par[3]
  alpha = par[4]
  
  `t_n+1` = dados$`t_n+1`        
  tn = dadosjuntos$t_total  
  X = dados$X
  
  fa = exp( -b1/X )
  L0    = ( fa *(`t_n+1`+tn)/gamma)^kappa
  L0tn  = ( (fa*tn)/gamma)^kappa
  return( exp(    (1/alpha * log( 1 + alpha*L0tn )) - 
                    (1/alpha * log( 1 + alpha*L0 ))
  ) 
  )
  
}

# Modelo TFAGP
par = M2[[2]]$par
dadosjuntos$R.rev <- R.prev.G.P(par = par, dados = dadosjuntos)

dadosjuntos$R.Geral <- R.prev.G.P_total(par = par, dados = dadosjuntos)

# Por sistema
R = dadosjuntos %>% ggplot(aes(x = `t_n+1`,y = R.rev, color=factor(X))) +
  geom_line(aes(x =`t_n+1`,y = R.rev,group = factor(B), color=factor(X) ))+
  facet_wrap(~B, ncol = 6)+
  labs(x = expression(paste("Funcionamento após último tempo de falha do sistema")), 
       y = expression(hat(R)(t)),
       colour = "Nível de aceleração") + 
  scale_color_manual(
    limits = c("1", "3", "5"),
    labels = c("Low", "Medium", "High"),
    values = c("#1F77B4", "#FF7F0E", "#2CA02C")  
  ) + theme(legend.position = "bottom");R


# Função para calcular a posição de x para y=0.5
find_x_for_y <- function(data) {
  approx(x = data$R.rev, y = data$`t_n+1`, xout = 0.5)$y
}


dd = dadosjuntos %>%
  nest(-S) %>%
  mutate(x_at_y0.5 = purrr::map_dbl(.x=data,.f=function(x)find_x_for_y(x))) %>%
  unnest_legacy() 


R = dd %>% 
  ggplot(aes(x=`t_n+1`, y = R.rev, color=factor(X))) +
  geom_line(aes(group = factor(S))) +
  facet_wrap(~B, ncol = 6) +
  geom_point(aes(x = x_at_y0.5, y = 0.5), color = "black", size = 1) +
  geom_segment(aes(x = 0, xend = x_at_y0.5, y = 0.5, yend = 0.5), linetype = "dashed", color = "black") +
  geom_segment(aes(x = x_at_y0.5, xend = x_at_y0.5, y = min(R.rev), yend = 0.5), linetype = "dashed", color = "black") +
  geom_label(aes(label = sprintf("%.2f", x_at_y0.5), x = x_at_y0.5+8, y = 0.5), 
             vjust = -0.4, color = "black", size = 3, label.size = 0.2
  ) +
  labs(x = expression(paste("Operation after last system failure time")),
       y = expression(hat(R)(t)),
       colour = "Acceleration level") + 
  scale_color_manual(
    limits = c("1", "3", "5"),
    labels = c("Low", "Medium", "High"),
    values = c("#1F77B4", "#FF7F0E", "#2CA02C"))  +
  theme(legend.position = "bottom"
  );R

ggsave(filename ="3.1.R_estimado.pdf", plot = R, width=10, height=5, dpi=600)                         

# Geral
RG = dadosjuntos %>% ggplot(aes(x=`t_n+1`,y=R.Geral)) +
  geom_line(aes(x=`t_n+1`,y=R.Geral))+
  labs(x=expression(paste("Operation after ",t[n]==300, " hs")), 
       y=expression(hat(R)(t)));RG

#ggsave(filename ="3.1.R_estimadoGeral.pdf", plot = RG, width=10, height=5, dpi=600)

