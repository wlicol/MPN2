###########################################
# These R scripts use the functions defined in MPN2-functions.R
# file for the paper
# "An Exhaustive Study Of Two-Node McCulloch-Pitts Networks"
# Wentian Li, Astero Provata, Thomas MacCarthy
# 2023-2025
# submitted to Journal of Theoretical Biology
###########################################

# list of examples:
#
#---------------------
# 1.  function MPMSdecition(choiceN=1,ruleNum=12,ruleA=c(0,-1,1,0),flag=-1,stateI=c(0,1,2,3),epsilon=0, steps=10)
# to determine the limiting dynamics of a rule
#
# for V1 (bipolar as it is) and rule-number, use MPMSdecition(choiceN=1, ruleNum=12, flag=-1, epsilon=0...)
#  or any other rule numbers
# for V2 (bipolar positive), use MPMSdecition(choiceN=1, ruleNum=12, flag=-1, epsilon=0.1...)
# for V3 (bipolar negative), use MPMSdecition(choiceN=1, ruleNum=12, flag=-1, epsilon=-0.1...)
# for V4 (binary as it is), use MPMSdecition(choiceN=1, ruleNum=12, flag=0, epsilon=0...)
# for V5 (binary positive), use MPMSdecition(choiceN=1, ruleNum=12, flag=0, epsilon=0.1...)
# for V6 (binary negative), use MPMSdecition(choiceN=1, ruleNum=12, flag=0, epsilon=-0.1...)
# to use rule table (a,b,c,d), use MPMSdecition(choiceN=0, ruleA=c(0,-1,1,0)...)
#  or any other rule tables
#
# printfull=1: print 4 rows for 4 initial conditions
# printfull=0: print one symbol representing dynamics
# printfull=-1: return a numerical value 1:8 for these dynamics
#  1 for F4
#  2 for F3
#  3 for F2
#  4 for F1
#  5 for M (2C+F1 or 2C+F2)
#  6 for 2C (one or two 2C)
#  7 for 3C
#  8 for 4C
# printfull=-2: return the final states (from 4 initial condition)
#
# F1,F2,F3,F4 if the limiting attractor consists of 1,2,3,4 fixed-points
# 2C if the limiting attractor consists of one or two 2-cycles
# M if the limiting attractor consists of one 2-cycle and one or two fixed-points
# 3C, 4C if the limiting attractor consists of 3-, 4-cycle
#
#---------------------
# 2. Table 1. limiting dynamics of 39 rules for V2 (bipolar positive)
#
#---------------------
# 3. eigenvalues of the transpose of Markov transition matrix for 39 rules
#
#---------------------
# 4. how mutation in the model changes the dynamics label of that model (for V1)
#
#---------------------
# 5. how mutation in the model changes the fixed point (for V4)
#
#---------------------
# 6. how change in the initial state changes the fixed point (for V4)
#
#---------------------
# 7. appendix Table A1: dynamics of all variants for 39 models
#


# 1
# --------------------------

MPMSdecision <- function(choiceN=1,ruleNum=12, ruleA=c(-1,0,-1,1), flag=-1, stateI=c(0,1,2,3), epsilon=0, steps=10, printfull=1){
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
   statetmp[i] <- MP1S1S(choiceN=choiceN,ruleNum=ruleNum, ruleA=ruleA,stateNum= statei, flag=flag, epsilon= epsilon)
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

# 2
# --------------------------
source("MPN2-functions.R")

listR <- c(
	c(53,26,25,54,27,81),	# mutualism
	c(29,2,1,30,3,57),	# competition
	c(35,8,20,7,36,48,9,21,63), # predator-prey
	c(44,23,24,51,17,16,18,45,72), # commensalism
	c(32,5,6,33,4,11,12,39,60) # amensalism
)

for(tmpR in listR){
 cat(tmpR, " ", Num2abcd(tmpR), " " )
 MPMSdecision(choiceN=1, ruleNum=tmpR, flag=-1, epsilon=0.1, printfull=0)
 cat("\n")
}

# ==========output===========
#	53   0 1 1 0  M  
#	26   -1 1 1 0  M  
#	25   -1 1 1 -1  M  
#	54   0 1 1 1  F2  
#	27   -1 1 1 1  F1  
#	81   1 1 1 1  F2  
#	29   0 -1 -1 0  M  
#	2   -1 -1 -1 0  M  
#	1   -1 -1 -1 -1  2C  
#	30   0 -1 -1 1  F2  
#	3   -1 -1 -1 1  M  
#	57   1 -1 -1 1  F3  
#	35   0 -1 1 0  4C  
#	8   -1 -1 1 0  3C  
#	20   -1 1 -1 0  3C  
#	7   -1 -1 1 -1  3C  
#	36   0 -1 1 1  F1  
#	48   0 1 -1 1  F1  
#	9   -1 -1 1 1  2C  
#	21   -1 1 -1 1  F1  
#	63   1 -1 1 1  F2  
#	44   0 0 1 0  F1  
#	23   -1 1 0 0  F1  
#	24   -1 1 0 1  M  
#	51   0 1 0 1  F2  
#	17   -1 0 1 0  2C  
#	16   -1 0 1 -1  2C  
#	18   -1 0 1 1  2C  
#	45   0 0 1 1  F1  
#	72   1 0 1 1  F3  
#	32   0 -1 0 0  F1  
#	5   -1 -1 0 0  2C  
#	6   -1 -1 0 1  M  
#	33   0 -1 0 1  F2  
#	4   -1 -1 0 -1  2C  
#	11   -1 0 -1 0  2C  
#	12   -1 0 -1 1  2C  
#	39   0 0 -1 1  F2  
#	60   1 -1 0 1  F3  

# 3
# --------------------------

fourEigenA <- rep(NA, 39)

for(j in 1:39){
 tmpR <- listR[j]
 nextState <- MP1S(choiceN=1, ruleNum=tmpR, flag=-1, epsilon=0)	#V1
 # nextState <- MP1S(choiceN=1, ruleNum=tmpR, flag=-1, epsilon=0.1)	#V2=V3
 # nextState <- MP1S(choiceN=1, ruleNum=tmpR, flag=0, epsilon=0)	#V4
 # nextState <- MP1S(choiceN=1, ruleNum=tmpR, flag=0, epsilon=0.1)	#V5
 # nextState <- MP1S(choiceN=1, ruleNum=tmpR, flag=0, epsilon=-0.1)	#V6

 mA <- matrix(0, nrow=4, ncol=4)
 for(i in 1:4){
  mA[i, nextState[i]+1 ] <-1
 }
 fourEigen  <- eigen(t(mA))$value
 fourEigenA[j] <- toString(fourEigen)
 cat(tmpR, "eigenvalues=", fourEigen, " dyn=") 

 MPMSdecision(choiceN=1, ruleNum=tmpR, flag=-1, epsilon=0, printfull=0)	#V1
 # MPMSdecision(choiceN=1, ruleNum=tmpR, flag=-1, epsilon=0.1, printfull=0)	#V2=V3
 # MPMSdecision(choiceN=1, ruleNum=tmpR, flag=0, epsilon=0, printfull=0)	#V4
 # MPMSdecision(choiceN=1, ruleNum=tmpR, flag=0, epsilon=0.1, printfull=0)	#V5
 # MPMSdecision(choiceN=1, ruleNum=tmpR, flag=0, epsilon=-0.1, printfull=0)	#V6
 cat("\n")
}

# this is to summarize all possible dynamics
table(fourEigenA)

# ==========output===========
#	53 eigenvalues= 1 1 1 -1  dyn=M  
#	26 eigenvalues= 1 -1 1 0  dyn=M  
#	25 eigenvalues= 1 -1 1 0  dyn=M  
#	54 eigenvalues= 1 1 0 0  dyn=F2  
#	27 eigenvalues= 1 0 0 0  dyn=F1  
#	81 eigenvalues= 1 1 0 0  dyn=F2  
#	29 eigenvalues= 1 1 1 -1  dyn=M  
#	2 eigenvalues= 1 -1 1 0  dyn=M  
#	1 eigenvalues= 1 -1 0 0  dyn=2C  
#	30 eigenvalues= 1 1 0 0  dyn=F2  
#	3 eigenvalues= 1 -1 1 0  dyn=M  
#	57 eigenvalues= 1 1 1 0  dyn=F3  
#	35 eigenvalues= 0+1i 0-1i 1+0i -1+0i  dyn=4C  
#	8 eigenvalues= -0.5+0.8660254i -0.5-0.8660254i 1+0i 0+0i  dyn=3C  
#	20 eigenvalues= -0.5+0.8660254i -0.5-0.8660254i 1+0i 0+0i  dyn=3C  
#	7 eigenvalues= -0.5+0.8660254i -0.5-0.8660254i 1+0i 0+0i  dyn=3C  
#	36 eigenvalues= 1 0 0 0  dyn=F1  
#	48 eigenvalues= 1 0 0 0  dyn=F1  
#	9 eigenvalues= 1 -1 0 0  dyn=2C  
#	21 eigenvalues= 1 0 0 0  dyn=F1  
#	63 eigenvalues= 1 1 0 0  dyn=F2  
#	44 eigenvalues= 1 0 0 0  dyn=F1  
#	23 eigenvalues= 1 0 0 0  dyn=F1  
#	24 eigenvalues= 1 -1 1 0  dyn=M  
#	51 eigenvalues= 1 1 0 0  dyn=F2  
#	17 eigenvalues= 1 -1 0 0  dyn=2C  
#	16 eigenvalues= 1 -1 0 0  dyn=2C  
#	18 eigenvalues= 1 -1 0 0  dyn=2C  
#	45 eigenvalues= 1 0 0 0  dyn=F1  
#	72 eigenvalues= 1 1 1 0  dyn=F3  
#	32 eigenvalues= 1 0 0 0  dyn=F1  
#	5 eigenvalues= 1 -1 0 0  dyn=2C  
#	6 eigenvalues= 1 -1 1 0  dyn=M  
#	33 eigenvalues= 1 1 0 0  dyn=F2  
#	4 eigenvalues= 1 -1 0 0  dyn=2C  
#	11 eigenvalues= 1 -1 0 0  dyn=2C  
#	12 eigenvalues= 1 -1 0 0  dyn=2C  
#	39 eigenvalues= 1 1 0 0  dyn=F2  
#	60 eigenvalues= 1 1 1 0  dyn=F3  
#	
#	-0.5+0.866025403784439i, -0.5-0.866025403784439i, 1+0i, 0+0i 
#	                                                           3 
#	                                     0+1i, 0-1i, 1+0i, -1+0i 
#	                                                           1 
#	                                                 1, -1, 0, 0 
#	                                                           9 
#	                                                 1, -1, 1, 0 
#	                                                           6 
#	                                                  1, 0, 0, 0 
#	                                                           8 
#	                                                  1, 1, 0, 0 
#	                                                           7 
#	                                 1, 1, 1, -0.999999999999999 
#	                                                           2 
#	                                                  1, 1, 1, 0 
#	                                                           3 
#	

# 4
# --------------------------

# meaning of row/column 1-9:
# 1,2,3,4 for F4, F3, F2, F1
# 5 for M (2C+F1 or 2C+F2)
# 6,7,8 for 2C,3C,4C
# 9 for N=0 or N=1 models. 

# limiting dynamics of V1
# two options: either treat N=0,N=1 rules as another class, or determine their dyn
LDV1 <- rep(NA, 81)
for(tmpR in 1:81){
 # if remove these "#", N=0,N=1 are treated as a diff class
 # abcd <- Num2abcd(tmpR)
 # if(abcd[2] ==0 && abcd[3] ==0){
  # LDV1[tmpR] <- 9
 #}else{
  LDV1[tmpR] <- MPMSdecision(choiceN=1,ruleNum=tmpR, flag=-1, epsilon=0, printfull=-1)
 #}
}
#coarse  graining
LDV1coarse <- LDV1
LDV1coarse[ LDV1coarse==2] <-1 
LDV1coarse[ LDV1coarse==3] <-1 
LDV1coarse[ LDV1coarse==4] <-1 
LDV1coarse[ LDV1coarse==6] <-5 
LDV1coarse[ LDV1coarse==8] <-7 

mutT <- matrix(nrow=9, ncol=9, 0)
mutTcg <- matrix(nrow=9, ncol=9, 0)
for(tmpR in 1:81){
 eq <- equivalent3(tmpR)
 abcd <- Num2abcd(tmpR)

 nei <- NeighborRules(ruleNum=tmpR)
 # cat(tmpR,"  ", abcd, " ", nei, "\n")
 # cat("rule=", tmpR, nei, "dyn->")


 for(tmpR2 in nei){
  mutT[LDV1[tmpR], LDV1[tmpR2]] <- mutT[LDV1[tmpR], LDV1[tmpR2]]+1
  mutTcg[LDV1coarse[tmpR], LDV1coarse[tmpR2]] <- mutTcg[LDV1coarse[tmpR], LDV1coarse[tmpR2]]+1
  # cat(" ", LDV1[tmpR2])
 }
 # cat("\n")
}

# arrange in this order as in the paper: F4, F2, M, 2C, 4C 
coreTable <- c(1,3,5,6,8,9)
mutT[coreTable, coreTable]/2

mutTcg[c(1,5,7), c(1,5,7)]/2

# total number of mutation counted: 216
# 


# 5
# --------------------------
# for Table 4 of the paper

# see the example-4 code above. V1coarse is coarse graining groups of V1 limiting dynamics
# whichV1class= 1	# fixed points
# whichV1class= 5	# 2-cycle or 2cycle+fixed-point
# whichV1class= 7		# 4-cycle

perSave <- NULL
for(tmpR in 1:81){
 #if(LDV1coarse[tmpR]== whichV1class){
  #V4 variant
  cat(tmpR, "->")
  finalS <- MPMSdecision(choiceN=1, ruleNum=tmpR, flag=0, epsilon=0, steps=10, printfull=-2)

  nei <- NeighborRules(ruleNum=tmpR)
  numSchanged <- 0
  for(tmpR2 in nei){
   finalN <- MPMSdecision(choiceN=1, ruleNum=tmpR2, flag=0, epsilon=0, steps=10, printfull=-2)
   nDif <- sum(finalS!=finalN)
   numSchanged <- numSchanged + nDif
   cat(nDif, " ")
  }
  totalS <- 4*length(nei)
  perRule <- 1-numSchanged/totalS
  perSave <- c(perSave, perRule)
  cat("per=", perRule,"\n")
 #}
} 

# 6
# --------------------------

perSave2 <- NULL
for(tmpR in 1:81){
 finalS <- MPMSdecision(choiceN=1, ruleNum=tmpR, flag=0, epsilon=0, steps=10, printfull=-2)
 nSame <- 0
 if(finalS[1] == finalS[2]){ nSame <- nSame+1}
 if(finalS[1] == finalS[3]){ nSame <- nSame+1}
 if(finalS[4] == finalS[3]){ nSame <- nSame+1}
 if(finalS[4] == finalS[2]){ nSame <- nSame+1}
 perSsame <- nSame/4
 perSave2 <- c(perSave2, perSsame)
 cat(tmpR, "-> ", perSsame, "\n")
}


# 7
# --------------------------


source("MPN2-functions.R")
source("MPN2-asynchronous.R")

cat("RuleNum a b c d V1 V2 V1A V2A ")
cat("V4 V5 V6 V4A V5A V6A\n")

for(i in 1:81){
 abcd <- Num2abcd(i)
 preR <- min( equivalent3(i)[1], i) 
 if(i == preR && (abs(abcd[2])+abs(abcd[3]) !=0) ){

  cat(i, abcd, " ")

  resV1  <- MPMSdecision(choiceN=1, ruleNum=i,  flag=-1, epsilon=0,  printfull=0)
  resV2  <- MPMSdecision(choiceN=1, ruleNum=i,  flag=-1, epsilon=0.1,  printfull=0)
  resV1A <- AMPMSdecision(choiceN=1, ruleNum=i,  flag=-1, epsilon=0, updateX=1, printfull=0)
  resV2A <- AMPMSdecision(choiceN=1, ruleNum=i,  flag=-1, epsilon=0.1, updateX=1, printfull=0)

  resV4  <- MPMSdecision(choiceN=1, ruleNum=i,  flag=0, epsilon=0,  printfull=0)
  resV5  <- MPMSdecision(choiceN=1, ruleNum=i,  flag=0, epsilon=0.1,  printfull=0)
  resV6  <- MPMSdecision(choiceN=1, ruleNum=i,  flag=0, epsilon=-0.1,  printfull=0)
  resV4A <- AMPMSdecision(choiceN=1, ruleNum=i,  flag=0, epsilon=0, updateX=1, printfull=0)
  resV5A <- AMPMSdecision(choiceN=1, ruleNum=i,  flag=0, epsilon=0.1, updateX=1, printfull=0)
  resV6A <- AMPMSdecision(choiceN=1, ruleNum=i,  flag=0, epsilon=-0.1, updateX=1, printfull=0)

  cat(resV1, resV2, resV1A, resV2A)
  cat("\t",resV4, resV5, resV6,resV4A, resV5A,resV6A, "\n")

 }
}
