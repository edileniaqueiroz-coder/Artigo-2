# MODELO TEMPO DE FALHA ACELERADO com  intensidade PLP

# Pacotes----
library(SimDesign)
library(maxLik)
library(tidyverse)
library(ggridges)

# ---
# INTENSIDADE DE BASE----
# ---
lambda00 <- function(t, gamma, kappa, modeloBase) {
  if ( modeloBase=='PLP' ) {
    return( (kappa/gamma) * (t/gamma)^(kappa-1) )
  } else 
  if ( modeloBase=='Linear' ) {
    return( (gamma*t+1)*kappa )
  } else 
  if ( modeloBase=='Log-Linear' ) {
    return( exp(kappa+gamma*t) )
  }
}
Lambda00 <- function(t, gamma, kappa, modeloBase) { 
  if ( modeloBase == 'PLP' ) {
    return( (t/gamma)^kappa )
  } else
  if ( modeloBase == 'Linear' ) {
    return( (1/2*gamma*t+1)*(kappa*t) )
  } else 
  if ( modeloBase == 'Log-Linear' ) {
    return( ( exp(gamma*t+kappa)-exp(kappa) )/gamma )
  }
}

# ---

uu <- function(f, lower, upper, tol = 1e-8, maxiter =1000L, ...) {
  f.lower <- f(lower, ...)
  f.upper <- f(upper, ...)
  val <- .External2(stats:::C_zeroin2, function(arg) f(arg, ...),
                    lower, upper, f.lower, f.upper, tol, as.integer(maxiter))
  return(val[1])
}




funcoes = function(ace,mod,fra,rel){
  
  # DEFININDO O FATOR DE ACELERACAO
  # ---
  if ( rel=='exponencial' ) {
    fatorAce <- function(x,b0,b1){ exp( b1*x ) }
  } else
    if ( rel=='potencia' ) {
      fatorAce <- function(x,b0,b1){ x**b1  }
    } else
      if ( rel=='arrhenius' ) {
        fatorAce <- function(x,b0,b1){ exp( -b1/x ) }
      } else
        if ( rel=='eyring' ) {
          fatorAce <- function(x,b0,b1){ aux=1/x; aux*exp( -b1*aux ) }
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
    lambda02 <- function(t,x,gamma,kappa,alpha,b0,b1){ 
      fa = fatorAce(x,b0,b1)
      return( fa*lambda01(fa*t,gamma,kappa,alpha) )
    }
    Lambda02 <- function(t,x,gamma,kappa,alpha,b0,b1){ 
      fa = fatorAce(x,b0,b1)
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
  return( tibble(lambda=list(lambda02), Lambda=list(Lambda02), FA=list(fatorAce)) )
}


funcoes_definidas <- funcoes(ace = TRUE, mod = 'PLP', fra = 'GA', rel = 'arrhenius')

# ---
# Passo 1:  Definindo as condições -----
# ---
# ---
# Passo 1:  Definindo as condições -----
# ---
Design <- 
  createDesign(
    N     = c(100),       # número de falhas esperada
    S     = c(30),        # número de sistemas observados
    gamma = 5,
    alpha = c(0.2),
    b0    = c(1.3),
    b1    = c(3), 
    tau    =  300,    # tempo máximo de observação (truncamento por tempo)
    acelerado = TRUE,
    modeloBase = 'PLP',
    fragilidade = c('-','GA','LP')[2],
    relacao = c('exponencial','potencia','arrhenius','eyring','expExp','eyrExp')[3]
  ) %>% 
  mutate(
    funcoes = purrr::pmap( .l=list(acelerado,modeloBase,fragilidade,relacao), .f=function(ace,mod,fra,rel){ funcoes(ace,mod,fra,rel) } )
  ) %>% 
  unnest_legacy()

niveisX = c(1,3,5)
Design =
  Design %>%
  mutate(
    kappa =
      purrr::pmap_dbl(.l=list(tau,gamma,alpha,b0,b1,N,Lambda), .f=function(TAU,GAMMA,ALPHA,B0,B1,NN,LAMBDA){
        fAux = function(x){ LAMBDA(t=TAU, x= mean(niveisX), gamma=GAMMA, kappa=x, alpha=ALPHA, b0=B0, b1=B1)-NN }
        aux = uu(f=fAux, tol=1e-250, lower=0, upper=1000)
        aux
      })
  )

Design

# Passo 2: Definindo as funções Generate-----
Generate <- function(condition, fixed_objects=NULL) {
  niveisX = c(1,3,5)
  N = condition$N
  S = condition$S
  b0 = condition$b0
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
  for ( s in 1:S ) {
    #
    t = 0
    i = 1
    while ( t[i]<tau ) {
      U = runif(n=1)
      D <- function(x){
        1 - exp( -Lambda(t=x+t[i], x=X[s], gamma=gamma, kappa=kappa, alpha=alpha, b0=b0, b1=b1) +
                    Lambda(t=t[i], x=X[s], gamma=gamma, kappa=kappa, alpha=alpha, b0=b0, b1=b1) ) - U
      }
      
      d = tryCatch(uu(f=D, tol=1e-200, lower=1e-80, upper=tau), error=function(x)0)
      t[i+1] = t[i]+d #; t
      i = i+1
    }
    t = t[-1]
    if ( t[length(t)]>tau ) t = t[1:(length(t)-1)]
    
    dados = rbind(dados,data.frame(t=t, S=s, X=X[s], N=length(t)))
    
  }
  return(dados)
}

dados = Generate(Design)
