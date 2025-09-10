###########################################
# These R functions are used in the paper
# "An Exhaustive Study Of Two-Node McCulloch-Pitts Networks"
# Wentian Li, Astero Provata, Thomas MacCarthy
# 2023-2025
# submitted to Journal of Theoretical Biology
###########################################

# list of functions:
#
#--------------------
# 1. Num2abcd: converting McCulloch-Pitts (MP) model number to 
# the parameter matrix (a,b,c,d): a is the weight for node-1 self-loop
# b is the weight for node-2 acting on node-1, c is the weight for node-1
# acting on node-2, and d is the weight for node-2 self-loop.
# For example: Num2abcd(ruleNum=1) ->  c(-1,-1,-1,-1)
# ruleNum has to be between 1 and 81.
#
#--------------------
# 2. Abcd2num: converting 4-parameter matrix (a,b,c,d) to MP model number.
# For example, Abcd2num(ruleA= c(-1,-1,-1,0) ) -> 2
#
#--------------------
# 3. StateA2N: convert a state array to a state number
# If the state is "bipolar", i.e., -1 or 1, use flag=-1
# If the state is "binary", i.e., 0 or 1, use flag=0
# The state numbers for 2-node models are 0,1,2,3.
# For example: StateA2N(a=c(-1,-1), flag=-1) -> 0
#
#--------------------
# 4. StateN2A: convert a state number (0,1,2,3) to a state array
# (e.g., state=0 -> c(-1,-1) for bipolar models, -> (0,0) for binary models.
# for bipolar models, use flag=-1. If flag !=-1, it is for binary models.
# For example: StateN2A(num=1, flag=1) -> c(0,1)
#
#--------------------
# 5. equivalent3: given a rule number, list three other rules that
# are equivalent (1) under node1-node2 switch; (2) (for bipolar)
# -1 <-> 1 switch ("gauge symmetry"); (3) combination of both #1 and #2.
# For example: equivalent3(ruleNum=12) -> c(58,18,76)
#
#--------------------
# 6. MP1S1S: MP model, map one state in one time step, given the model number & state number
# Usage:
# MP1S1S(choiceN=1, ruleNum=12, ruleA=c(-1,0,-1,1), stateNum=0, flag=-1, epsilon=c(0,0))
#  choiceN: is set to 1, ruleNum argument is used to select which rule to use. if not equal
#	to 1, ruleA argument (a,b,c,d array) is used to select the rule.
#  ruleNum: MP rule number (1-81)
#  ruleA: MP rule by 4 parameters a,b,c,d. E.g. ruleA=c(0, -1, 1, 0) for predator-prey model
#  stateNum: state number (0,1,2,3). E.g., stateNum=0 -> (-1,-1) state if flag=-1;
#	but -> (0,0) if flag is 0.
#  epsilon: 0 for "as it is" variants (var1,var4). small positive number for var2,var5
#	small negative number for var3, var6. (optional) if epsilon is an array, one 
#	epsilon for node1, second epsilon for node2
#
# MP variant 1 (bipolar as it is): flag=-1, epsilon=0
# MP variant 2 (bipolar slightly positive): flag=-1, epsilon=small positive (e.g 0.1)
# MP variant 3 (bipolar slightly negative): flag=-1, epsilon=small negative (e.g. -0.1)
# MP variant 4 (binary as it is): flag=0 , epsilon=0
# MP variant 5 (binary slightly positive): flag=0 , epsilon= small positive (e.g 0.1)
# MP variant 6 (binary slightly negative): flag=0 , epsilon= small negative (e.g -0.1)
# (optional) is epsilon=c(0.1, -0.1) is an array, then one for node1, another for node2
#
#--------------------
# 7. MP1S: MP model, mapping all 4 states to 4 new states in one step, given the model number
# Usage:
# MP1S(choiceN=1,ruleNum=12, ruleA=c(0,-1,1,0),flag=-1,stateI=c(0,1,2,3),epsilon=0)
#  choiceN: is set to 1, ruleNum argument is used to select which rule to use. if not equal
#	to 1, ruleA argument (a,b,c,d array) is used to select the rule.
#  ruleNum: MP rule number (1-81)
#  ruleA: MP rule by 4 parameters a,b,c,d. E.g. ruleA=c(0, -1, 1, 0) for predator-prey model
#  stateNum: state number (0,1,2,3). E.g., stateNum=0 -> (-1,-1) state if flag=-1;
#	but -> (0,0) if flag is 0.
#  epsilon: 0 for "as it is" variants (var1,var4). small positive number for var2,var5
#	small negative number for var3, var6. 
#  stateI: the initial states. the  default value is c(0,1,2,3), the four states, 
#	which are (-1,-1), (-1,1), (1,-1) (1,1) if flag=-1, and (0,0), (0,1), (1,0), (1,1) 
#	if flag=0.
#
#--------------------
# 8. MPMSprint: MP model, mapping all 4 states in multiple-steps (MS), and print the results
# Usage:
# MPMSprint(choiceN=1,ruleNum=12,ruleA=c(0,-1,1,0),flag=-1,stateI=c(0,1,2,3),epsilon=0,steps=10)
# Examples:
#
# MPMSprint(choiceN=0, ruleA=c(0,1,-1,0), steps=20)
# num: 47  rule: 0 -1 1 0 
# 0 =>13201320132013201320
# 1 =>32013201320132013201
# 2 =>01320132013201320132
# 3 =>20132013201320132013
#
# MPMSprint(choiceN=1, ruleNum=12, steps=7)
# num: 12  rule: -1 0 -1 1 
# 0 =>2020202
# 1 =>3131313
# 2 =>0202020
# 3 =>1313131
#
# MPMSprint(choiceN=1, ruleNum=12, steps=7, epsilon=0.1)
# num: 12  rule: -1 0 -1 1 
# 0 =>3131313
# 1 =>3131313
# 2 =>0313131
# 3 =>1313131
#
#--------------------
# 9. NeighborRules: given a MP model number, list all other MP models that are 1-Hamming
# distance away from that model
# Example: (R41 is the model without any links, therefore both +1 and -1 links are neighbors)
# NeighborRules(ruleNum=41)
# [1] 14 68 32 50 38 44 40 42
#
# Example: (R1 is the (-1,-1,-1,-1) model; only  negative link switching to no link leads
# to a neighbor):
# NeighborRules(ruleNum=1)
# [1] 28 10  4  2  
#
#--------------------
# NeighborState: 
# Examples:
# NeighborState(0)
# [1] 1 2
# NeighborState(1)
# [1] 0 3
# NeighborState(2)
# [1] 0 3
# NeighborState(3)
# [1] 1 2






#--------------------------------------------------------------------------------
# 1
# ruleA is a 4-element array

Num2abcd <- function(ruleNum=1){
 ne <- 4       # number of matrix elements
 maxrulenum <- 81     # can't be larger than that
 minrulenum <- 1      # can't be smaller than that
 if(ruleNum <= maxrulenum & ruleNum >= minrulenum){
        ruleA <- rep(NA, ne)
        tmp <- ruleNum-1
        for(i in 1:ne){
         ruleA[ne-i+1] <- tmp %%3
         tmp <- tmp - ruleA[ne-i+1]
         ruleA[ne-i+1] <- ruleA[ne-i+1] -1
         tmp <- tmp/3
        }
 }else{         # no result
  ruleA <- rep(NA, ne)
 }
 ruleA
}

#--------------------------------------------------------------------------------
# 2
# ne: number of elements

Abcd2num <- function(ruleA){
if( length(ruleA)==4){
 # NOTE: not fully protected against a,b,c,d not -1,0,1
 ne <- 4
 ruleNum = 0
 for(i in ne:1){
   ruleNum <- ruleNum + (ruleA[i]+1)*3^{ne-i}
 }
 ruleNum <- ruleNum+1   # first rule is rule #1, not rule #0
}else{
 ruleNum <- NA
}
 ruleNum
}

#--------------------------------------------------------------------------------
# 3
# flag is either -1 (bipolar) or 0 (binary)

StateA2N <- function(a=c(-1,-1), flag=-1){
if((length(a)==2) & (flag==-1 | flag==0)){
 #NOTE: not fully protected against flag=-1 but there is a 0, or flag=0 but there is a -1
 # (-1,1) state
 sumtmp <- 0
 for(i in 1:2){
  sumtmp <- sumtmp + (a[i]-flag)*2^(2+flag-i)
 }
}else{
 sumtmp <- NA
}
 sumtmp
}

#--------------------------------------------------------------------------------
# 4
StateN2A <- function(num, flag=-1){
if(num>=0 & num<=3){
 x0 <- num%%2
 x1 <- (num-x0)/2
 tmpa <- c(x1, x0)
 if(flag==-1){
  tmpa <- 2*tmpa-1
 }
}else{
 tmpa <- NA
}
 tmpa
}

#--------------------------------------------------------------------------------
# 5

equivalent3 <- function(ruleNum=12){
if(ruleNum<=81 & ruleNum>=1){
 abcd <- Num2abcd(ruleNum)
 a <- abcd[1]
 b <- abcd[2]
 c <- abcd[3]
 d <- abcd[4]
 a1 <- d
 d1 <- a
 b1 <- c
 c1 <- b
 ruleT12 <- Abcd2num( c(a1,b1,c1,d1))
 a2 <- a
 d2 <- d
 b2 <- -b
 c2 <- -c
 ruleG <- Abcd2num( c(a2,b2,c2,d2))
 a3 <- a1
 d3 <- d1
 b3 <- -b1
 c3 <- -c1
 ruleT12G <- Abcd2num( c(a3,b3,c3,d3))
 tmp <- c(ruleT12, ruleG, ruleT12G)
}else{
 tmp <- c(NA,NA,NA)
}
 tmp
}

#--------------------------------------------------------------------------------
# 6
# choiceN=1 -> use the ruleNum input, choiceN !=1 use ruleA input
# stateNum = 0,1,2,3 for the four states (flag=-1 lead to bipolar states, flag=0 for binary states)
# epsilon is usually a scalar, 0 for "as it is" models, small positive value for  var2,var5
# small negative value for var3, var6. If epsilon is an array, then node1 and node2 use
# different variants.

MP1S1S <- function(choiceN=1,ruleNum=12,ruleA=c(0,-1,1,0),stateNum=0,flag=-1,epsilon=c(0,0))
{
 # NOTE: haven't added protection against incorrect input choices

 # to be compatible with previous version
 if(length(epsilon)==1){
  epsilonA <- c(NA,NA)
  epsilonA[1] <- epsilon
  epsilonA[2] <- epsilon
  epsilon <- epsilonA
 }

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
 for(i in 1:2){
  tmp <- sum(parM[i,] * state)
   if(flag==-1){
    stateNew[i] <- ifelse( abs(tmp+epsilon[i]) >0,  sign(tmp+epsilon[i]), state[i])
   }else{
    stateNew[i] <- ifelse( abs(tmp+epsilon[i]) >0,  (sign(tmp+epsilon[i])+1)/2, state[i])
   }
 }
 stateNewN <- StateA2N(a=stateNew, flag=flag)
 stateNewN
}

#--------------------------------------------------------------------------------
# 7
# stateI are 0,1,2,3, or can be in other orders
# choiceN is either 1 (use rule number) or not-1 (use a,b,c,d parameters in an array)
# flag=-1 for bipolar states, flag=0 for binary states.
# epsilon=0 for "as it is" models, epsilon=(e.g.)0.1 for positive models, =(e.g.)-0.1 for negative modesl.
# res the returned output after one step

MP1S <- function(choiceN=1,ruleNum=12, ruleA=c(0,-1,1,0), flag=-1, stateI=c(0,1,2,3), epsilon=0){
 res <- rep(NA,4)
 # stateI can be 0,1,2,3
 for(i in 1:4){
  statei <- stateI[i]
  res[i] <-  MP1S1S(choiceN=choiceN,ruleNum=ruleNum,ruleA=ruleA,stateNum=statei,flag=flag,epsilon=epsilon)
 }
 res
}

#--------------------------------------------------------------------------------
# 8
# For explanation of the arguments, see #6 and #7
# steps (e.g.)=10: number of steps

MPMSprint <- function(choiceN=1,ruleNum=12,ruleA=c(0,-1,1,0),flag=-1,stateI=c(0,1,2,3),epsilon=0, steps=10)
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
   statetmp[i] <-  MP1S1S(choiceN=choiceN,ruleNum=ruleNum, ruleA=ruleA, stateNum= statei,  flag=flag, epsilon=epsilon)
   cat(statetmp[i])
  }
  cat("\n")
 }
}

#--------------------------------------------------------------------------------
# 9
NeighborRules <- function(ruleNum=12){
if(ruleNum <=81 & ruleNum>=1){
 abcd <- Num2abcd(ruleNum)
 a <- abcd[1]
 b <- abcd[2]
 c <- abcd[3]
 d <- abcd[4]
 tmp <- NULL
 for(newa in c(a-1 , a+1)){
  if(abs(newa) < 2){
        # cat(newa, b, c, d, "\n")
        tmp <- c(tmp, Abcd2num( c(newa,b,c,d)) )
  }
 }
 for(newb in c(b-1 , b+1)){
  if(abs(newb) < 2){
        # cat(a, newb, c, d, "\n")
        tmp <- c(tmp, Abcd2num( c(a,newb,c,d)) )
  }
 }
 for(newc in c(c-1 , c+1)){
  if(abs(newc) < 2){
        # cat(a, b, newc, d, "\n")
        tmp <- c(tmp, Abcd2num( c(a,b,newc,d)) )
  }
 }
 for(newd in c(d-1 , d+1)){
  if(abs(newd) < 2){
        # cat(a, b, c, newd, "\n")
        tmp <- c(tmp, Abcd2num( c(a,b,c,newd)) )
  }
 }
}else{
 tmp <- NA
}
 tmp
}

#--------------------------------------------------------------------------------
# 10

NeighborState <- function( state0=0){
if(state0 <0 | state0>3){
 tmp <- NA
}else{
 if(state0==0 || state0==3){
  tmp <- c(1,2)
 }else{
  if(state0==1 || state0==2){
   tmp <- c(0,3)
  }
 }
}
 tmp
}




