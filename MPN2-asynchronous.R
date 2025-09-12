
AMP1S1S <- function(choiceN=1,ruleNum=12,ruleA=c(0,-1,1,0),stateNum=0,flag=-1,epsilon=0, updateX=1)
{
 # NOTE: haven't added protection against incorrect input choices
 # remove epsilon array. i.e. same epsilon for both node1 and node2

 # either enter rule number of abcd itself (mainly for the situation w/ noise)
 if(choiceN==1){
  abcd <- Num2abcd(ruleNum)
 }else{
  abcd <- ruleA
 }
 state <- StateN2A(num=stateNum,flag=flag)
 stateNew <- c(NA, NA)
 # use matrix operation to simplify the steps
 parM <- matrix(abcd, ncol=2, byrow=T)

 if(updateX==1){
  i <- 1
  j <- 2
 }else{
  i <- 2
  j <- 1
 }

 tmp <- sum(parM[i,] * state)
 if(flag==-1){
  stateNew[i] <- ifelse( abs(tmp+epsilon) >0,  sign(tmp+epsilon), state[i])
 }else{
  stateNew[i] <- ifelse( abs(tmp+epsilon) >0,  (sign(tmp+epsilon)+1)/2, state[i])
 }

 # replace i's value first
 state[i] <- stateNew[i]

 tmp <- sum(parM[j,] * state)
 if(flag==-1){
  stateNew[j] <- ifelse( abs(tmp+epsilon) >0,  sign(tmp+epsilon), state[j])
 }else{
  stateNew[j] <- ifelse( abs(tmp+epsilon) >0,  (sign(tmp+epsilon)+1)/2, state[j])
 }


 stateNewN <- StateA2N(a=stateNew, flag=flag)
 stateNewN
}

AMP1S <- function(choiceN=1,ruleNum=12, ruleA=c(0,-1,1,0), flag=-1, stateI=c(0,1,2,3), epsilon=0,updateX=1){
 res <- rep(NA,4)
 # stateI can be 0,1,2,3
 for(i in 1:4){
  statei <- stateI[i]
  res[i] <-  AMP1S1S(choiceN=choiceN,ruleNum=ruleNum,ruleA=ruleA,stateNum=statei,flag=flag,epsilon=epsilon,updateX=updateX)
 }
 res
}

AMPMSprint <- function(choiceN=1,ruleNum=12,ruleA=c(0,-1,1,0),flag=-1,stateI=c(0,1,2,3),epsilon=0, steps=10, updateX=1)
{
 if(choiceN==1){
  cat("num:", ruleNum, " rule:", Num2abcd(ruleNum),"\n")
 }else{
  cat("num:", Abcd2num(ruleA), " rule:", ruleA,"\n")
 }
 statetmp <- stateI
 # for each i print the subsequent states
 for(i in 1:4){
  cat(stateI[i],"=>")
  for(j in 1:steps){
   statei <- statetmp[i]
   statetmp[i] <-  AMP1S1S(choiceN=choiceN,ruleNum=ruleNum, ruleA=ruleA, stateNum= statei,  flag=flag, epsilon=epsilon, updateX=updateX)
   cat(statetmp[i])
  }
  cat("\n")
 }
}



AMPMSdecision <- function(choiceN=1,ruleNum=12, ruleA=c(-1,0,-1,1), flag=-1, stateI=c(0,1,2,3), epsilon=0, steps=10, updateX=1,printfull=1){
 abcd <- Num2abcd(ruleNum)
 if(printfull==1){ cat("num:", ruleNum, " rule:", abcd,"\n") }
 statetmp <- stateI
 # keep track of number of fixed-pt, 2C, 3C...
 numF=0
 num2=0
 num3=0
 num4=0
 codeR <- c("F4","F3","F2", "F1","M", "2C","3C","4C")
 # for each i print the subsequent states
 for(i in 1:4){
  if(printfull==1){ cat(i-1,"=>")}
  for(j in 1:steps){
   statei <- statetmp[i]
   statetmp[i] <- AMP1S1S(choiceN=choiceN,ruleNum=ruleNum, ruleA=ruleA,stateNum= statei, flag=flag, epsilon= epsilon, updateX=updateX)
   if(printfull==1){ cat(statetmp[i])}
   # save four step results
   if(j== steps-4){
    state4=statetmp[i]
   } else{
    if(j== steps-3){
    state3=statetmp[i]
    }else{
     if(j== steps-2){
     state2=statetmp[i]
    }else{
     if(j== steps-1)
      state1=statetmp[i]
    }
    }
   }
  } # end of time steps
  state0= statetmp[i]
  if(state0==state1){ numF <- numF+1
  } else{
   if(state0==state2){ num2 <- num2+1}
   else{
    if(state0==state3){ num3 <- num3+1}
    else{ if(state0==state4){ num4 <- num4+1} }
   }
  }
  if(printfull==1){ cat("\t", state4,state3,state2,state1,state0, "\n") }
 } # end of 4 initial states

 numElem <- length(unique(statetmp))    # will be used to determine F1, F2,F3, F4
 if(printfull==1){
  cat("final set=", statetmp, " ", numElem,"\n")
  # cat("numF ", numF, "num2 ", num2, "num3 ", num3, "num4 ", num4,"\n")
 }

  if(numF==4){
   fixedN <- paste("F",numElem,sep="")
   if(fixedN =="F1"){ code <- 4}
   if(fixedN =="F2"){ code <- 3}   
   if(fixedN =="F3"){ code <- 2}
   if(fixedN =="F4"){ code <- 1}
   # cat(" ",fixedN)    #fixed point
  }else{
   if(num4 >0){  #4C
        code <- 8
   }
   if(num3 >0){ #3C
        code <- 7
   }
   if(num2 ==4){  #2C
        code <- 6
   }
   if(numF>0 && num2 > 0){ # M
        code <- 5
   }    #mixed fixed pt and 2c
  }

  # what to do in these three situations: printfull=0,-1,-2
  # print the final result (limiting dynamics label of the rule), nothing else
  if(printfull == 0){
        # cat(codeR[code],"\n")
        cat(codeR[code]," ")    # no new line
  }else{
  # return the limiting dynamics code
  if(printfull == -1){
        # cat("printfull=", printfull, "code=", code,"\n")
        code
  }else{
  # return the 1-time point set (useful for fixed-pt)
  if(printfull == -2){
        # cat("printfull=", printfull, "final state=", statetmp,"\n")
        statetmp
  }
  }
  }
}

