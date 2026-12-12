#
# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above
#
# Find out more about building applications with Shiny here:
#
#    http://shiny.rstudio.com/
#
# age-structured population dynamics ----


# Define UI for application that draws a histogram
ui <- fluidPage(
    tags$head(tags$style("#distPlot { min-height: 560px; }")),

    # Application title
    titlePanel("Fish Game：資源を残しながら漁獲する"),

    # Sidebar with a slider input for number of bins 
    sidebarLayout(
        sidebarPanel(
          HTML("<p><b>ルール</b></p>"),
          HTML("<ol> <li> 1～9年目まで、毎年の漁獲尾数（その年に何匹獲るか）を決めてください。
                     <li> 10年目に30匹以上の魚を残したうえで、9年間の累積漁獲尾数をできるだけ多くしてください。 </ol>"),
          HTML("＊魚を獲っても、毎年、親魚が産んだ卵から新しい魚（1歳魚）が加入します。<br>
                ＊魚の色は年齢を表します（クリーム色：1歳、オレンジ：2～3歳、朱色：4歳以上）。<br><hr>"),  
          
          
          conditionalPanel(
                condition = "input.start == false",
                selectInput("sd",
                            "難易度",
                            choices = c("やさしい（加入に偶然の年変動なし）" = "かんたん",
                                        "難しい（加入が年によって変動）" = "むずかしい",
                                        "とても難しい（加入の年変動が大きい）" = "ちょうむず"),
                            selected = "かんたん"),
                
                checkboxInput("start", "ゲーム開始")
            ),
          conditionalPanel(
                condition = "input.start == true  & input.year1 == false",
                #condition = "input.start == true  & input.catch1 < 0",
                sliderInput("catch1",
                        "1年目の漁獲尾数",
                        min =01,
                        max = 120,
                        value = 0),
                #submitButton("けってい", icon("refresh")),
                checkboxInput("year1", "決定")
                
            ),
            conditionalPanel(
                condition = "input.year1 == true & input.year2 == false",
                sliderInput("catch2",
                            "2年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year2", "決定")
            ),
            conditionalPanel(
                condition = "input.year2 == true & input.year3 == false",
                sliderInput("catch3",
                            "3年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year3", "決定")
            ),
            conditionalPanel(
                condition = "input.year3 == true & input.year4 == false",
                sliderInput("catch4",
                            "4年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year4", "決定")
            ),
            conditionalPanel(
                condition = "input.year4 == true & input.year5 == false",
                sliderInput("catch5",
                            "5年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year5", "決定")
            ),
            conditionalPanel(
                condition = "input.year5 == true & input.year6 == false",
                sliderInput("catch6",
                            "6年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year6", "決定")
            ),     
            conditionalPanel(
                condition = "input.year6 == true & input.year7 == false",
                sliderInput("catch7",
                            "7年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year7", "決定")
            ),   
            conditionalPanel(
                condition = "input.year7 == true & input.year8 == false",
                sliderInput("catch8",
                            "8年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year8", "決定")
            ),   
            conditionalPanel(
                condition = "input.year8 == true & input.year9 == false",
                sliderInput("catch9",
                            "9年目の漁獲尾数",
                            min = 0,
                            max = 120,
                            value = 0),
                checkboxInput("year9", "決定")
            ),   
            #actionButton("year1", "けってい", icon = NULL, width = NULL)
          # Button
          conditionalPanel(
            condition = "input.year9 == true",
            textInput("name", "名前（レポートと照合するため、できれば入力してください）", "name"),
            downloadButton("data", "結果をダウンロード（CSV）")
          ),  
        ),

        # Show a plot of the generated distribution
        mainPanel(
           # 画面の高さに合わせる（タイトルの分を引く）。小さい画面でも潰れないよう下限を設ける
           plotOutput("distPlot", height="calc(100vh - 110px)")
        )
    )
)

# Define server logic required to draw a histogram
server <- function(input, output) {
  
  # 乱数シードは学生（セッション）ごとに1回だけ決める。
  # 決定のたびに引き直すと、過ぎた年の加入まで変わってしまうため。
  seed_val <- sample.int(.Machine$integer.max, 1)
  message("internal seed: ", seed_val)
  
  sim_res <- eventReactive(
    list(input$year1, input$year2, input$year3,
         input$year4, input$year5, input$year6,
         input$year7, input$year8, input$year9),
  {
    catch_number_given <- c(input$catch1,input$catch2,input$catch3,input$catch4,
                            input$catch5,input$catch6,input$catch7,input$catch8,
                            input$catch9)
    year_decision <- c(input$year1,input$year2,input$year3,input$year4,
                       input$year5,input$year6,input$year7,input$year8,
                       input$year9)
    
    catch_number_given[year_decision==FALSE] <- NA
    
    sd_val <- ifelse(input$sd=="かんたん",0, ifelse(input$sd=="むずかしい", 0.5, 0.9))
    
    if(input$year9==TRUE){
      back.color <- "yellow"
    }
    else{
      back.color <- rgb(0.1,0.3,0.7,0.4)
    }
    pop_dyn(Fc=rep(0,100),R0=R0,M=M,nage=nage,nyear=nyear,init_number=init_number,
                     interactive=TRUE,debug_mode=FALSE,shiny_mode=TRUE,seed=seed_val,
                     fish_image="fish_anime.png",xngrid=15,yngrid=8,background_color=back.color,
                     catch_number_given=catch_number_given, sd=sd_val)
  })
  
  output$distPlot <- renderPlot({
    res <- sim_res()
    # 上：海の魚、下：漁獲尾数（左）と資源尾数（右）を横に並べる
    gridExtra::grid.arrange(res$g1, gridExtra::arrangeGrob(res$g2, res$g3, ncol=2),
                            nrow=2, heights=c(3,2))
  })
  
  # Downloadable csv of selected dataset ----
  output$data <- downloadHandler(
      filename = function() {
        tmp <- str_sub(as.character(Sys.time()),1,16) %>%
          stringr::str_replace(" ", "-") %>%
          stringr::str_replace(":", "-") 
        print(tmp)
        stringr::str_c("fish_game", tmp, ".csv", sep = "")
      },
      content = function(filename) {
        catch_number_given <- c(input$catch1,input$catch2,input$catch3,input$catch4,
                                input$catch5,input$catch6,input$catch7,input$catch8,
                                input$catch9)
        print(catch_number_given)
        print(nyear)
        
        res <- sim_res()
        char_name <- as.character(input$name)
        res <- as_tibble(t(res$nfish)) %>%
          mutate(catch=res$catch_number, name=char_name)
        write.csv(x=res, file=filename)        
      }
    )        

}

library(shiny)
library(png)
library(grid)
library(ggthemes)
library(tidyverse)

source("functions.R", encoding="UTF-8", local=FALSE)
shinyApp(ui = ui, server = server)
