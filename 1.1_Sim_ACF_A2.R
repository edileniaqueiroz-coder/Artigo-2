# MODELO TEMPO DE FALHA ACELERADO com  intensidade PLP

# Pacotes----
library(SimDesign)
library(maxLik)
library(tidyverse)
library(ggridges)

# ---
# VEROSSIMILHANÇA -----
# --

logLik <- function(par, dados, tau, lambda, Lambda) {

  b1 = par[1]
  gamma = exp(par[2])
  kappa = exp(par[3])
  alpha = exp(par[4])
  
  
  x     = model.matrix(~X+S, data=dados) %>% as_tibble() %>% pull(X)
  x.sis = model.matrix(~X+S, data=dados) %>% unique() %>% as_tibble() %>% pull(X)
  t     = dados$t
  tau   = dados %>% group_by(S) %>% summarise(t=max(t)) %>% pull(t) 

  
  lambdaAux = lambda(t=t, x=x, gamma=gamma, kappa=kappa, alpha=alpha, 
                     b1=b1)
  LambdaAux = Lambda(t=tau, x=x.sis, gamma=gamma, kappa=kappa, alpha=alpha, 
                     b1=b1)
  
  logLambdaAux = as.numeric(log(lambdaAux));
  logRAux = -as.numeric(LambdaAux)
  
  ll = sum( logLambdaAux, na.rm=TRUE ) + sum( logRAux, na.rm=TRUE )
  if( !is.finite(ll) ) { ll = -1e50 }
  
  return( ll )
}

uu <- function(f, lower, upper, tol = 1e-8, maxiter =1000L, ...) {
  f.lower <- f(lower, ...)
  f.upper <- f(upper, ...)
  val <- .External2(stats:::C_zeroin2, function(arg) f(arg, ...),
                    lower, upper, f.lower, f.upper, tol, as.integer(maxiter))
  return(val[1])
}

niveisX = c(0.5,1,3)

# ---
# Passo 1:  Definindo as condições -----
# ---~

Design <- 
  createDesign(
    N           = c(20,40,60,80,100),     # número de falhas observados
    S           = c(6,12,21),             # número de sistemas observados
    gamma       = 5,
    alpha       = c(0.2,0.8,1.5)[1],
    b1          = c(0.5),   
    tau         =  200,   
    acelerado   = TRUE,
    modeloBase  = 'PLP',
    fragilidade = c('-','GA','LP')[1],
    relacao     = c('exponencial','potencia','arrhenius','eyring','expExp','eyrExp')[1:4]
  ) %>% 
  mutate(
    funcoes = purrr::pmap(
      .l=list(acelerado,modeloBase,fragilidade,relacao), .f=function(ace,mod,fra,rel){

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
              lambda01 <- function(t,amma,kappa,alpha){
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
          lambda02 <- function(t,x=NULL,gamma,kappa,alpha,b0=NULL,b1=NULL){ 
            return( lambda01(t,gamma,kappa,alpha) )
          }
          Lambda02 <- function(t,x=NULL,gamma,kappa,alpha,b0=NULL,b1=NULL){ 
            return( Lambda01(t,gamma,kappa,alpha) )
          }
        }
        # RETORNA FUNCOES DEFINIDAS
        # ---
        return( tibble(lambda=list(lambda02), Lambda=list(Lambda02)) )
      }
    )
  ) %>% 
  unnest_legacy()


Design =
  Design %>%
  mutate(
    kappa =
      purrr::pmap_dbl(.l=list(tau,gamma,alpha,
                              b1,N,Lambda), .f=function(TAU,GAMMA,ALPHA,
                                                        B1,NN,LAMBDA){
                                fAux = function(x){ LAMBDA(t=TAU, x= mean(niveisX), gamma=GAMMA, kappa=x, alpha=ALPHA, 
                                                           b1=B1)-NN }
                                aux = uu(f=fAux, tol=1e-250, lower=0, upper=100)
                                aux
                              })
  )



# Passo 2: Definindo as funções Generate-----
Generate <- function(condition, fixed_objects=NULL) {
   #browser()
  niveisX = c(0.5,1,3)
  N = condition$N
  S = condition$S
  b1 = condition$b1
  kappa = condition$kappa
  gamma = condition$gamma
  alpha = condition$alpha
  tau = condition$tau
  relacao = condition$relacao
  X = rep(niveisX,each=S/3) 
  Lambda = condition$Lambda[[1]]
  
  acelerado = condition$acelerado           
  modeloBase = condition$modeloBase
  fragilidade = condition$fragilidade
  
  dados = c()

  for (s in 1:S){
    #
    t = 0
    i = 1
    while ( t[i]<tau ) {
      U = runif(n=1)
      D <- function(x){
        1 - exp( -Lambda(t=x+t[i], x=X[s],gamma=gamma, kappa=kappa, alpha=alpha,  
                         b1=b1) + 
                   Lambda(t=t[i], x=X[s], gamma=gamma, kappa=kappa, alpha=alpha, 
                          b1=b1) ) - U
      }
      d = tryCatch(uu(f=D, tol=1e-200, lower=1e-80, upper=tau), error=function(x)NULL)
      t[i+1] = t[i]+d
      i = i+1
    } 
    t = t[-1]
    if ( t[length(t)]>tau ) t = t[1:(length(t)-1)]

    dados = rbind(dados,data.frame(t=t, S=s, X=X[s], N=length(t)))
  }

  return(dados)
}

# Passo 3: Definindo as funções Analyse ----
Analyse <- function(condition,dat,fixed_objects = NULL){
  #browser()
  S     = condition$S
  b1    = condition$b1
  beta  = c(b1) 
  kappa = condition$kappa
  gamma = condition$gamma
  alpha = condition$alpha
  tau   = condition$tau
  
  acelerado   = condition$acelerado           
  modeloBase  = condition$modeloBase
  fragilidade = condition$fragilidade
  relacao     = condition$relacao
  lambda      = condition$lambda[[1]]
  Lambda      = condition$Lambda[[1]]
  
  dados = dat

  if ( fragilidade !='-' ) {
  start = c(b1, log(gamma),  log(kappa), log(alpha) ) 
  
  lo    = start - 0.75*abs(start)
  up    = start + 0.75*abs(start)
  
  B = c(-lo,up)
  A = matrix(c(
    c(1,0,0,0#,0
      ),
    c(0,1,0,0#,0
      ),
    c(0,0,1,0#,0
      ),
    c(0,0,0,1#,0
      ),
    #c(0,0,0,0,1),
    #
    c(-1,0,0,0#,0
      ),
    c(0,-1,0,0#,0
      ),
    c(0,0,-1,0#,0
      ),
    c(0,0,0,-1#,0
      )
    #c(0,0,0,0,-1)
  ),
  ncol=4, byrow=TRUE)
  
  } else
    if ( fragilidade =='-' ) {
      start = c(b1, log(gamma),  log(kappa)) 
      
      lo    = start - 0.75*abs(start)
      up    = start + 0.75*abs(start)

      B = c(-lo,up)
      A = matrix(c(
        c(1,0,0#,0
          ),
        c(0,1,0#,0
          ),
        c(0,0,1#0
          ),
        #c(0,0,0,1),
        #
        c(-1,0,0#0
          ),
        c(0,-1,0#0
          ),
        c(0,0,-1#0
          )
        #c(0,0,0,-1)
      ),
      ncol=3, byrow=TRUE)
    }

  se = NaN
  j = 0
  while ( any(is.nan(se)) ) {
    #
    if ( j>0 ) { dados = Generate(condition) }
    mod <- tryCatch(
      maxLik(
        logLik      = logLik,
        start       = start,
        method      = 'NM',
        constraints = list(ineqA=A, ineqB=B),
        lambda      = lambda,
        Lambda      = Lambda,
        dados       = dados,
        tau         = tau
      ),
      # optim(
      #   par    = start,
      #   fn     = logLik,
      #   method = "L-BFGS-B",
      #   lambda = lambda,
      #   Lambda = Lambda,
      #   dados  = dados,
      #   lower  = lo,  # Limite inferior
      #   upper  = up,         # Limite superior
      #   #control = list(fnscale=-1, parscale=c(1,1,1,1e-1)),
      #   hessian = TRUE
      # ),
      
      error = function(x)NULL
    )

    es = mod$estimate #
    se = tryCatch(sqrt(-diag(solve(mod$hessian))), error=function(x)NULL)
    j = j+1
    
    
  }
  
 # browser()
  li = es-qnorm(0.975)*se
  ls = es+qnorm(0.975)*se
  
  if ( !any(is.na(es)) ) {
    if ( fragilidade=='-' ){
      
      es[2:3] = exp(es[2:3])
      li[2:3] = exp(li[2:3])
      ls[2:3] = exp(ls[2:3])
      
        # Estimativas e intervalos de confiança
          b1    = es[1]; se.b1    = se[1]  ;li.b1 = li[1];      ls.b1 = ls[1]
          gamma = es[2]; se.gamma = se[2]  ;li.gamma = li[2];   ls.gamma = ls[2]
          kappa = es[3]; se.kappa = se[3]  ;li.kappa = li[3];   ls.kappa = ls[3]
          alpha = NA;    se.alpha = NA     ;li.alpha = NA;      ls.alpha = NA
        
          
        # Guardando em um tabela
        ret <- tibble(
          # Estimativas
          b1_hat    = b1,
          gamma_hat = gamma,
          kappa_hat = kappa, 
          alpha_hat = alpha,
          
          se.b1 = se.b1,
          se.gamma = se.gamma,
          se.kappa = se.kappa,
          se.alpha = se.alpha,
          li.b1     = li.b1,    ls.b1    = ls.b1,
          li.gamma  = li.gamma, ls.gamma = ls.gamma,
          li.kappa  = li.kappa, ls.kappa = ls.kappa,
          li.alpha  = li.alpha, ls.alpha = ls.alpha,
          cont      = j
        )
        
    } else 
      if (fragilidade != '-'){
        
        es[2:4] = exp(es[2:4])
        li[2:4] = exp(li[2:4])
        ls[2:4] = exp(ls[2:4])
        
        # Estimativas e intervalos de confiança
        b1    = es[1];      li.b1 = li[1];      ls.b1 = ls[1]
        gamma = es[2];   li.gamma = li[2];   ls.gamma = ls[2]
        kappa = es[3];   li.kappa = li[3];   ls.kappa = ls[3]
        alpha = es[4];   li.alpha = li[4];   ls.alpha = ls[4]
        
        
        # 
        # Guardando em um tabela
        ret <- tibble(
          # Estimativas
          b1_hat    = b1,
          gamma_hat = gamma,
          kappa_hat = kappa, 
          alpha_hat = alpha,
          # IC
          li.b1     = li.b1,    ls.b1    = ls.b1,
          li.gamma  = li.gamma, ls.gamma = ls.gamma,
          li.kappa  = li.kappa, ls.kappa = ls.kappa,
          li.alpha  = li.alpha, ls.alpha = ls.alpha,
          cont = j
        )      
      }  
  } else {
    warning("Não foi possível calcular os erros.", domain = NA)
    
    ret <- tibble(
      # Estimativas
      b1_hat    = NA,
      gamma_hat = NA,
      kappa_hat = NA,
      alpha_hat = NA,
      
      # IC
      li.b1    = NA, ls.b1    = NA,
      li.gamma = NA, ls.gamma = NA,
      li.kappa = NA, ls.kappa = NA,
      li.alpha = NA, ls.alpha = NA,
      cont = j
    )
  }
  
  ret
}

# Passo 4: Definindo as funções Summarise ----
Summarise <- function(condition, results, fixed_objects = NULL) {

  b1    = condition$b1
  kappa = condition$kappa
  gamma = condition$gamma
  alpha = condition$alpha
    B   = c(b1,gamma,kappa,alpha)

  
  obs_bias = tryCatch( apply(apply(results[,c("b1_hat", "gamma_hat", "kappa_hat", "alpha_hat")],MARGIN=1,FUN=function(x){ abs((x-B)/B) }),MARGIN=1,FUN=mean) )
  obs_RMSE = tryCatch(SimDesign::RMSE(estimate=results[,c("b1_hat", "gamma_hat", "kappa_hat", "alpha_hat")], parameter=B, type='RMSE'), error = function(x)NA ) # 
  obs_SRMSE = tryCatch(SimDesign::RMSE(estimate=results[,c("b1_hat", "gamma_hat", "kappa_hat", "alpha_hat")], parameter=B, type='SRMSE'), error = function(x)NA ) 
  PC.b1    = tryCatch(ECR(CIs = na.omit(results[c("li.b1","ls.b1")]), parameter = b1), error = function(x)NA )
  PC.gamma = tryCatch(ECR(CIs = na.omit(results[c("li.gamma","ls.gamma")]), parameter = gamma), error = function(x)NA )
  PC.kappa = tryCatch(ECR(CIs = na.omit(results[c("li.kappa","ls.kappa")]), parameter = kappa), error = function(x)NA )
  PC.alpha = tryCatch(ECR(CIs = na.omit(results[c("li.alpha","ls.alpha")]), parameter = alpha), error = function(x)NA )
  

  ret <- c(
    MAPE     = obs_bias, 
    RMSE     = obs_RMSE,
    SRMSE    = obs_SRMSE,
    PC.b1    = PC.b1,
    PC.kappa = PC.kappa,
    PC.gamma = PC.gamma,
    PC.alpha = PC.alpha

  )
  return(ret)
}


#+++++++++++
# Passo 5: Execultar a simulação -----
#+++++++++++

Res <- runSimulation(
  design       = Design,
  replications = 1000,
  generate     = Generate,
  analyse      = Analyse,
  summarise    = Summarise,
  parallel     = TRUE,
  ncores       = 7,
  packages     = c('tibble','maxLik',"tidyverse")
)


















#SimClean()


Resnovo=Res
save.image("Resnovo.Rdata")


 
 
 
 
 
 
 
 
 # Transformar os dados para long format
 library(tidyr)
 dados_long <- pivot_longer(Res , cols = starts_with("bias"), names_to = "bias_type", values_to = "bias_value")
 
 
 # install.packages("RColorBrewer")  # Install
 # library("RColorBrewer")   
 
 # Criar o gráfico
 ggplot(dados_long , aes(x = N, y = bias_value, color = as.factor(S))) +
   geom_point() +
   geom_line() +
   facet_wrap(relacao~ bias_type ) +
   labs(
     title = "Modelo TFA com aceleração exponencial sem fragilidade ",
     x = "N",
     y = "PC",
     color = "Sistema"
   ) +scale_fill_brewer(n=8,palette = "Set3")+
   ylim(0, 0.5) +geom_hline(yintercept = 0.95, linetype = "dashed") +
   theme_minimal()
 
 
 
 alpha = c(0.1,1,100)
 
 log(alpha)/alpha
 
  0.8/(1+alpha*0.9)

  1/alpha * log(1+alpha*70)
t=100

kappa = 1.5
  
 ( kappa * log(t)) / alpha
tibble(
  alpha = list(c(seq(0.01,50,len=500),1)),
  kappa = 0.5,
  gamma = 3,
  beta1 = 0.2,
  x = 2 
) %>% unnest_legacy() %>% 
  mutate( t = list(seq(0,200000,len=100))) %>% 
  unnest_legacy() %>% 
  mutate(fx = (1/alpha) * ( log( 1+alpha * (1/gamma)^{kappa} * t^kappa* exp(kappa*beta1*x) ) )
           #(1/alpha) *( log (alpha) - kappa*log(gamma)+ kappa*log(t) + kappa *beta1*x )
           ) %>% 
  #filter(alpha==10) %>% 
  ggplot()+
  geom_line(aes(x=t,y=fx, color = alpha, group = alpha))+
  coord_cartesian(ylim = c(0,0.25))






