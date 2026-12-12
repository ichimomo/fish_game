# define functions ----
get.SPR0 <- function(M,maa,waa,output="simple"){
  nage <- length(M)
  S <- exp(-M)
  N <- numeric()
  N[1] <- 1
  for(i in 2:(nage-1)) N[i] <- N[i-1]*S[i-1]
  N[nage] <- N[nage-1] * S[nage]/(1-S[nage])
  SPR0 <- sum(N * maa * waa)
  if(output=="simple") return(SPR0) else return(listN2(N,SPR0))
}

get.ab.bh <- function(h,R0,biopars){
  SPR0 <- get.SPR0(biopars$M,biopars$maa,biopars$waa)
  S0 <- R0*SPR0    
  beta <- (5*h-1)/(4*h*R0)
  alpha <- SPR0*(1-h)/(4*h)
  a <- 1/alpha
  b <- beta/alpha
  return(tibble::lst(SPR0,R0,h,S0,a,b))
}
SRF_BH <- function (x, a, b)  a * x/(1 + b * x)

caa.est.mat <- function(naa,saa,waa,M,catch.obs,Pope,set_max1=TRUE){
  if(set_max1==TRUE) saa <- saa/max(saa)
  tmpfunc <- function(logx,catch.obs=catch.obs,naa=naa,saa=saa,waa=waa,M=M,out=FALSE,Pope=Pope){
    x <- exp(logx)
    if(isTRUE(Pope)){
      caa <- naa*(1-exp(-saa*x))*exp(-M/2)
    }
    else{
      caa <- naa*(1-exp(-saa*x-M))*saa*x/(saa*x+M)
    }
    wcaa <- caa*waa
    if(out==FALSE){
      return(log((sum(wcaa,na.rm=T)-catch.obs)^2))
    }
    else{
      return(caa)
    }
  }
  tmp <- optimize(tmpfunc,log(c(0.000001,10)),catch.obs=catch.obs,naa=naa,saa=saa,waa=waa,M=M,Pope=Pope,out=FALSE)#,tol=.Machine$double.eps)
  tmp2 <- tmpfunc(logx=tmp$minimum,catch.obs=catch.obs,naa=naa,saa=saa,waa=waa,M=M,Pope=Pope,out=TRUE)
  return(list(x=exp(tmp$minimum),caa=tmp2))
}

# 魚の形（胴体＝楕円、尾びれ＝三角）を描くレイヤー ----
# pos: x, y, cell_number 列を持つデータ、len: 胴体の半径（グリッド間隔10に対する大きさ）
# year: 年。向きと位置のずれをセル番号と年から決める（乱数を使わないので資源の計算に影響しない）
fish_layers <- function(pos, len, fill, year=1){
  n <- nrow(pos)
  if(n == 0) return(NULL)
  a <- len; b <- len*0.75
  k <- pos$cell_number
  h <- function(salt) (sin(k*12.9898 + year*78.233 + salt) * 43758.5453) %% 1  # 0〜1の擬似乱数
  dir <- ifelse(h(1) < 0.5, 1, -1)                 # 1: 右向き、-1: 左向き
  cx <- pos$x + (h(2) - 0.5) * 2 * 2.0             # 横に最大±2ずらす
  cy <- pos$y + (h(3) - 0.5) * 2 * 2.0             # 縦に最大±2ずらす
  th <- seq(0, 2*pi, length.out=16)
  body <- tibble(x=rep(cx, each=length(th)) + a*cos(th),
                 y=rep(cy, each=length(th)) + b*sin(th),
                 id=rep(seq_len(n), each=length(th)))
  tail <- tibble(x=rep(cx, each=3) + rep(dir, each=3)*c(-0.8, -1.6, -1.6)*a,
                 y=rep(cy, each=3) + c(0, 0.9, -0.9)*b,
                 id=rep(seq_len(n), each=3))
  eye <- tibble(x=cx + dir*0.5*a, y=cy + 0.15*b)
  list(geom_polygon(data=tail, aes(x=x, y=y, group=id), fill=fill, color="#2B2B2B"),
       geom_polygon(data=body, aes(x=x, y=y, group=id), fill=fill, color="#2B2B2B"),
       geom_point(data=eye, aes(x=x, y=y), size=0.6, color="grey20"))
}

# popluation dynamics ----
# determine dimension of population
pop_dyn <- function(nyear=100, nage=5, sd=0, seed=1, M=0.1, Fc=rep(0.3,nyear), h=0.7, R0=100,
                    init_number=10,
                    interactive=FALSE, # when true, Fc is used for population dynamics                    
                    xngrid=12, yngrid=10,
                    debug_mode=FALSE,
                    fish_image="fish.png",
                    catch_number_given=rep(10,nyear),
                    shiny_mode=FALSE, 
                    label_all=FALSE,
                    background_color=rgb(0.1,0.3,0.7,0.4)){
  nfish <- array(0,dim=c(nage,nyear),
                 dimnames=list(age=1:nage,year=1:nyear))
  rec_error <- array(0,dim=c(nyear),
                     dimnames=list(year=1:nyear))
  catch_number <- rep(0,nyear)
  
  # fish position
  fish_position <- expand.grid(x=(1:xngrid)*10, y=(1:yngrid)*10,
                               year=str_c("Y",1:nyear)) %>% 
    as_tibble() %>%
    mutate(value=0) %>% 
    pivot_wider(names_from=year, values_from=value) %>%
    mutate(cell_number=1:(xngrid*yngrid),image=fish_image) 
  
  sd_vector <- sd
  set.seed(seed)
  rec_error[] <- rnorm(length(rec_error)/length(sd_vector), -0.5*sd_vector^2, sd_vector)
  
  # definition of SR parameter 
  SR_pars_true <- list(BH=get.ab.bh(h=h,R0=R0,tibble(M=M,maa=c(0,0,1,1,1),waa=rep(1,5)))[c("a","b")],
                       HS=list(a=2, b=100))
  
  # population dynamics
  nfish[,1] <- init_number
  for(i in 1:nyear){
    if(i>1){
      if(isTRUE(interactive)){
        if(!isTRUE(debug_mode)&&!isTRUE(shiny_mode)){
          tmp <- NA
          while(is.na(tmp)){
            tmp <- readline(str_c(i-1,"Year: how many fish?")) %>%
              as.numeric()
            if(is.na(tmp)) print("Enter number again\n")
          }
          catch_number[i-1] <- tmp
        }
        else{ catch_number[i-1] <- catch_number_given[i-1] }
        if(is.na(catch_number[i-1])) break()
        if(catch_number[i-1]>sum(nfish[,i-1])){
          g1 <- g2 <- ggplot() + 
            theme_solid()+scale_colour_pander() + 
            theme(plot.background = element_rect(fill = "gray"))  + 
            ggtitle("Extinction")
          print(g1)
          #g1 <- g1 + geom_image(data=tibble(x=1,y=1,img="extinction.png"),aes(x=x, y=y, image=img),size=0.5,asp=3)
          break()         
         }
        Fc[i-1] <- caa.est.mat(nfish[,i-1],rep(1,nage),rep(1,nage),rep(M,nage),
                               catch_number[i-1],Pope=FALSE,set_max1=TRUE)$x
      }
      if(!isTRUE(interactive)){
        catch_number[i-1] <- sum(Fc[i-1]/(Fc[i-1]+M) * nfish[,i-1] * (1-exp(-Fc[i-1]-M)))
      }
      # forward cal
      for(a in 2:nage){
        nfish[a,i] <- nfish[a-1,i-1] * exp(-Fc[i-1]-M) 
      }
      nfish[nage,i] <- nfish[nage,i] + nfish[a,i-1] * exp(-Fc[i-1]-M)
      SRF <- SRF_BH
      nfish[1,i] <- SRF(x=sum(nfish[-1:-2,i]),
                        a=SR_pars_true$BH$a, 
                        b=SR_pars_true$BH$b) * exp(rec_error[i])
    }
    
    # plot（画面に出すのは最後の年だけなので、図はその年だけ作る）
    is_last <- i==nyear || (isTRUE(interactive) && (isTRUE(debug_mode)||isTRUE(shiny_mode)) && (is.na(catch_number_given[i]) || catch_number_given[i] > sum(nfish[,i])))
    if(isTRUE(interactive) && is_last){
      # fish distribution
      dat <- tibble(age=1:nage,fish=nfish[,i])
      fish_dist <- purrr::map(1:nrow(dat),
                              function(x) rep(dat$age[x], round(dat$fish[x]))) %>% unlist()
      
      fish_position[,i+2] <- 0
      if(length(fish_position$cell_number) < length(fish_dist)){
        fish_dist <- fish_dist[1:length(fish_position$cell_number)]  
      }
      tmp <- sample(fish_position$cell_number, length(fish_dist))
      fish_position[tmp,i+2] <- fish_dist
      
      # 海の背景：海面（明るい水色）から深いところ（濃い青）へのグラデーション＋砂地
      sea_top <- (yngrid+1)*10
      nband <- 12
      band_ymax <- sea_top - (0:(nband-1))*sea_top/nband
      band_ymin <- band_ymax - sea_top/nband
      band_ymax[1] <- Inf; band_ymin[nband] <- -Inf
      g1 <- ggplot() +
        annotate("rect", xmin=-Inf, xmax=Inf, ymin=band_ymin, ymax=band_ymax,
                 fill=colorRampPalette(c("#A9DDF0", "#1F5F99"))(nband)) +
        annotate("rect", xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=3, fill="#E9D8A6") +
        fish_layers(fish_position[fish_position[,i+2]==1,], len=2.0, fill="#FFF4C2", year=i) +
        fish_layers(fish_position[fish_position[,i+2]>1 & fish_position[,i+2]<4,], len=2.7, fill="#FFB347", year=i) +
        fish_layers(fish_position[fish_position[,i+2]>3,], len=3.2, fill="#E4572E", year=i) +
        coord_cartesian(xlim=c(0,xngrid+1)*10, ylim=c(0,yngrid+1)*10) +
        theme_solid()+scale_colour_pander() +              
        theme(plot.background = element_rect(fill = background_color)) 
      
      # 漁獲尾数：魚を1匹ずつ描き、20匹ごとに横へ列を並べる（1年に大量に獲っても、ほかの年が埋もれない）
      # 表示するのは漁獲を決めた年（1〜i-1年目）だけ
      per_col <- 20
      catch_dat <- tibble(year=seq_len(i-1), catch=catch_number[seq_len(i-1)])
      fish_dat <- catch_dat %>% dplyr::filter(catch>0) %>%
        rowwise() %>% reframe(year=year, k=0:(catch-1), ncol=ceiling(catch/per_col)) %>%
        mutate(x=year + (k%/%per_col - (ncol-1)/2)*0.14, y=k%%per_col + 0.5)
      g2 <- ggplot() +
        geom_point(data=fish_dat, aes(x=x-0.04, y=y), shape=17, size=1.6, colour="#2B2B2B") +
        geom_point(data=fish_dat, aes(x=x, y=y), shape=21, size=2.6, fill="#FFB347", colour="#2B2B2B", stroke=0.3) +
        geom_text(data=catch_dat, aes(x=year, y=-2, label=catch), colour="#1A5276", fontface="bold", size=4.5) +
        coord_cartesian(xlim=c(0.5,nyear-0.5), ylim=c(-3.5,per_col+0.5)) +
        scale_x_continuous(breaks=1:(nyear-1)) +
        scale_y_continuous(breaks=NULL) +
        ggtitle(str_c("Total catch number: ", sum(catch_dat$catch))) +
        theme_minimal() +
        theme(plot.background = element_rect(fill = background_color, colour = NA),
              panel.background = element_rect(fill = "#F6EEDC", colour = NA),
              panel.grid = element_blank(),
              axis.title = element_blank(),
              plot.title = element_text(face="bold", colour="#1A5276", hjust=0.5, size=15),
              legend.position="none")
      
      # 資源尾数：表示中の年（1〜i年目）までの線。平均もその年までで計算する
      biom_data <- tibble(year=seq_len(i), biomass=colSums(nfish)[seq_len(i)])
      g3 <- ggplot(biom_data) +
        geom_hline(yintercept=30, linetype="dashed", colour="#E4572E", linewidth=0.8) +
        annotate("text", x=nyear+0.4, y=30, label="Target:\n30+ fish\nin year 10", hjust=0, vjust=1.1,
                 colour="#E4572E", fontface="bold", size=3.6, lineheight=0.9)
      if(i==nyear){
        # 答え合わせ（10年目の画面）でだけ、MSYを実現する資源尾数を示す
        g3 <- g3 +
          geom_hline(yintercept=Bmsy, linetype="dotted", colour="#2E8B57", linewidth=0.9) +
          annotate("text", x=nyear+0.4, y=Bmsy, label=str_c("B_MSY\n= ", round(Bmsy)), hjust=0, vjust=-0.2, lineheight=0.9,
                   colour="#2E8B57", fontface="bold", size=3.8)
      }
      g3 <- g3 +
        geom_line(aes(x=year,y=biomass), col="#1A5276", linewidth=1) +
        geom_point(aes(x=year,y=biomass), col="#1A5276", size=2) +
        coord_cartesian(ylim=c(0,130), xlim=c(0.5,nyear+1.8)) +
        scale_x_continuous(breaks=1:nyear) +
        labs(x="year", y="fish number",
             title=str_c("Average fish number (year 1-", i, "): ", round(mean(biom_data$biomass)))) +
        theme_minimal() +
        theme(plot.background = element_rect(fill = background_color, colour = NA),
              panel.background = element_rect(fill = "white", colour = NA),
              panel.grid.minor = element_blank(),
              panel.grid.major.x = element_blank(),
              plot.title = element_text(face="bold", colour="#1A5276", hjust=0.5, size=15),
              legend.position="none")
      
      
      #          g1 <- g1 + geom_label(data=tibble(x=xngrid*10/2, y=yngrid*10*0.9, label=str_c(i,"年め: 魚の数 ", round(sum(nfish[,i])), "匹")),
      g1 <- g1 + geom_label(data=tibble(x=xngrid*10/2, y=yngrid*10*0.9, label=str_c(i," year: ", round(sum(nfish[,i])), "fish")),          
                            mapping=aes(x=x,y=y,label=label), size=5,
                            fill="white", col="#1A5276", fontface="bold")
      
      
      
      if(isTRUE(label_all)){
        g2 <- g2 +  geom_label(data=tibble(1:nyear, y=catch_number),
                               mapping=aes(x=x,y=y,label=y), size=7,
                               fill="white", col="#1A5276", fontface="bold")
      }
      
      if(!isTRUE(shiny_mode)) gridExtra::grid.arrange(g1,g2,g3)
      
    }
  }      
  # if(isTRUE(shiny_mode)) gridExtra::grid.arrange(g1,g2)
  if(!isTRUE(interactive)){
    g1 <- ggplot(data=tibble(x=1:nyear,y=apply(nfish,2,sum)))+
      geom_point(aes(x=x,y=y))
  }
  ssb <- colSums(nfish[-1:-2,])
  biom <- colSums(nfish)
  #nfish <- nfish %>% as_tibble() %>% bind_cols(nfish, ssb, biom)
  res <- tibble::lst(nfish,ssb, biom, g1,catch_number,Fc)
  if(isTRUE(shiny_mode)){
    res$g2 <- g2
    res$g3 <- g3
  }
  return(res)
  
}

nage <- 5
nyear <- 10
M <- 0.3
K <- 120
pop0 <- pop_dyn(Fc=rep(0,100),R0=10,M=M,nage=nage,nyear=100,init_number=30)

R0 <- 10*120/colSums(pop0$nfish)[100] # determin R0
pop0 <- pop_dyn(Fc=rep(0,100),R0=R0,M=M,nage=nage,nyear=100,init_number=30)

# calc Fmsy
x <- optimize(function(x)  pop_dyn(Fc=rep(x,100),R0=R0,M=M,nage=nage,nyear=100,init_number=30)$catch_number[99],
         c(0,1), maximum=TRUE)
pop_msy <- pop_dyn(Fc=rep(x$maximum,100),R0=R0,M=M,nage=nage,nyear=100,init_number=30)
MSY_15year <- sum(pop_msy$catch_number[1:14])
Fmsy <- x$maximum
Bmsy <- sum(pop_msy$nfish[,100])

init_number <- pop0$nfish[,100]

if(0){
  
res <- pop_dyn(Fc=rep(0,100),R0=R0,M=M,nage=nage,nyear=nyear,init_number=init_number,
             interactive=TRUE,debug_mode=TRUE,shiny_mode=TRUE,
             fish_image="fish.png",xngrid=15,yngrid=8,
             catch_number_given=rep(10,9))

res <- pop_dyn(Fc=rep(0,100),R0=R0,M=M,nage=nage,nyear=nyear,init_number=init_number,
               interactive=TRUE,debug_mode=TRUE,shiny_mode=TRUE,
               fish_image="fish_anime.png",xngrid=20,yngrid=10,sd=0,
               catch_number_given=rep(10,9))

library(patchwork)
wrap_plots(list(res$g1,res$g2, res$g3), ncol=1)

}

             