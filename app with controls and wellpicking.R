library(shiny)
library(bslib)
library(tidyverse)
library(scales)

# settings ----------------------------------------------------------------
temp_window <- c(75, 85)  # x range shown on the melt curve plots

genotype_levels  <- c("wt", "het", "hom", "NA")
genotype_colours <- c(wt = "darkgreen", het = "red", hom = "darkred", "NA" = "grey50")

# control type -> selectize input id, and the genotype each control should give
control_inputs    <- c("wt control" = "ctrl_wt", "het control" = "ctrl_het",
                       "hom control" = "ctrl_hom", "NTC" = "ctrl_ntc")
expected_genotype <- c("wt control" = "wt", "het control" = "het",
                       "hom control" = "hom", "NTC" = "NA")

line_colours  <- c(sample = "grey30", "wt control" = "darkgreen", "het control" = "red",
                   "hom control" = "darkred", NTC = "goldenrod")
plate_colours <- c(sample = "white", "wt control" = "palegreen3", "het control" = "salmon",
                   "hom control" = "indianred3", NTC = "khaki", excluded = "grey85")

# helpers -----------------------------------------------------------------

# place well names (A1 or A01 style) on a plate grid
plate_layout <- function(wells) {
  tibble(position = wells) %>%
    mutate(
      row = match(toupper(str_extract(position, "^[A-Za-z]+")), LETTERS),
      col = as.integer(str_extract(position, "\\d+$")),
      y   = -row  # negative so row A sits at the top
    )
}

# call genotypes: find local maxima on each full curve, then ask which
# maxima fall inside the wt and mutant regions
call_genotypes <- function(data, wt_region, mut_region) {
  peaks <- data %>%
    group_by(position) %>%
    arrange(temp, .by_group = TRUE) %>%
    filter(deriv > lag(deriv) & deriv > lead(deriv)) %>%
    ungroup()

  wells_with_peak <- function(r) {
    peaks %>%
      filter(between(temp, r$xmin, r$xmax), between(deriv, r$ymin, r$ymax)) %>%
      pull(position) %>%
      unique()
  }
  wt_pos  <- wells_with_peak(wt_region)
  mut_pos <- wells_with_peak(mut_region)

  tibble(position = unique(data$position)) %>%
    mutate(
      wt_allele  = position %in% wt_pos,
      mut_allele = position %in% mut_pos,
      genotype = case_when(
        wt_allele & !mut_allele ~ "wt",
        wt_allele &  mut_allele ~ "het",
        !wt_allele & mut_allele ~ "hom",
        TRUE                    ~ "NA"
      ) %>% factor(levels = genotype_levels)
    )
}

region_rect <- function(r, fill) {
  annotate("rect", xmin = r$xmin, xmax = r$xmax, ymin = r$ymin, ymax = r$ymax,
           fill = fill, alpha = 0.4)
}

# user interface ----------------------------------------------------------
ui <- fluidPage(
  theme = bs_theme(bootswatch = "simplex"),
  titlePanel("Melt curve genotyping (naglu)", windowTitle = "Genotyping from melt curves"),

  tabsetPanel(

    # input data ------------------------------------------------------------
    tabPanel(
      title = "Input data",
      fileInput("files", label = "Choose TXT files", multiple = TRUE,
                accept = c("text/plain", ".txt")),
      tableOutput("files")
    ),

    # wells and controls -----------------------------------------------------
    tabPanel(
      title = "Wells",
      sidebarLayout(
        sidebarPanel(
          selectizeInput("wells_include", "Wells to analyse", choices = NULL, multiple = TRUE),
          actionButton("wells_all", "Select all"),
          actionButton("wells_none", "Clear"),
          hr(),
          h5("Control wells"),
          selectizeInput("ctrl_wt",  "wt controls",          choices = NULL, multiple = TRUE),
          selectizeInput("ctrl_het", "het controls",         choices = NULL, multiple = TRUE),
          selectizeInput("ctrl_hom", "hom controls",         choices = NULL, multiple = TRUE),
          selectizeInput("ctrl_ntc", "No template controls", choices = NULL, multiple = TRUE)
        ),
        mainPanel(
          p("Drag over wells on the plate to select them, then choose what to do with them."),
          plotOutput("plate_map", height = "450px",
                     brush = brushOpts(id = "plate_brush", resetOnNew = TRUE)),
          div(
            style = "margin-top: 10px;",
            actionButton("plate_include", "Include"),
            actionButton("plate_exclude", "Exclude"),
            actionButton("plate_wt",  "Set as wt control"),
            actionButton("plate_het", "Set as het control"),
            actionButton("plate_hom", "Set as hom control"),
            actionButton("plate_ntc", "Set as NTC"),
            actionButton("plate_unmark", "Unmark control")
          )
        )
      )
    ),

    # peak regions -----------------------------------------------------------
    tabPanel(
      title = "Peak regions",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          p("Drag a box over a peak on the plot, then assign it:"),
          actionButton("set_mut", "Set as mutant region", class = "btn-danger"),
          actionButton("set_wt",  "Set as wt region",     class = "btn-success"),
          hr(),
          h5("Fine tune"),
          fluidRow(
            column(6, numericInput("mut_temp_min", "Mut temp min", 79,   step = 0.1)),
            column(6, numericInput("mut_temp_max", "Mut temp max", 82,   step = 0.1))
          ),
          fluidRow(
            column(6, numericInput("mut_deriv_min", "Mut deriv min", 20000,  step = 1000)),
            column(6, numericInput("mut_deriv_max", "Mut deriv max", 100000, step = 1000))
          ),
          fluidRow(
            column(6, numericInput("wt_temp_min", "wt temp min", 82.4, step = 0.1)),
            column(6, numericInput("wt_temp_max", "wt temp max", 84.5, step = 0.1))
          ),
          fluidRow(
            column(6, numericInput("wt_deriv_min", "wt deriv min", 20000,  step = 1000)),
            column(6, numericInput("wt_deriv_max", "wt deriv max", 100000, step = 1000))
          )
        ),
        mainPanel(
          width = 9,
          plotOutput("myPlot", height = "600px",
                     brush = brushOpts(id = "melt_brush", resetOnNew = TRUE))
        )
      )
    ),

    # called genotypes -------------------------------------------------------
    tabPanel(
      title = "Called genotypes",
      plotOutput("genotypeplot", height = "500px"),
      h4("Control check"),
      tableOutput("control_table"),
      downloadButton(outputId = "downloadGeno", label = "Download genotype table")
    )
  )
)

# server function ---------------------------------------------------------
server <- function(input, output, session) {

  output$files <- renderTable(input$files)

  # read and join derivative and temperature files ------------------------
  data <- reactive({
    req(input$files)
    files <- input$files

    read_melt <- function(pattern, value_name) {
      path <- files %>% filter(grepl(pattern, name)) %>% pull(datapath)
      validate(need(length(path) >= 1,
                    paste0("No uploaded file has '", pattern, "' in its name.")))
      read_delim(path, delim = "\t", skip = 8, show_col_types = FALSE) %>%
        pivot_longer(starts_with("Reading"), names_to = "Reading", values_to = value_name) %>%
        dplyr::select(position = `Well Location`, Reading, all_of(value_name))
    }

    left_join(read_melt("deriv", "deriv"), read_melt("temper", "temp"),
              by = c("position", "Reading")) %>%
      arrange(position, temp)
  })

  all_wells <- reactive(str_sort(unique(data()$position), numeric = TRUE))

  # when new data arrive, fill the well choices (all wells analysed, no controls)
  observeEvent(all_wells(), {
    wells <- all_wells()
    updateSelectizeInput(session, "wells_include", choices = wells, selected = wells)
    for (id in control_inputs) {
      updateSelectizeInput(session, id, choices = wells, selected = character(0))
    }
  })

  # well status: sample type and whether it is analysed --------------------
  well_status <- reactive({
    status <- tibble(position = all_wells(), sample_type = "sample")
    for (type in names(control_inputs)) {
      status$sample_type[status$position %in% input[[control_inputs[[type]]]]] <- type
    }
    status %>% mutate(included = position %in% input$wells_include)
  })

  # select all / none
  observeEvent(input$wells_all,
               updateSelectizeInput(session, "wells_include", selected = all_wells()))
  observeEvent(input$wells_none,
               updateSelectizeInput(session, "wells_include", selected = character(0)))

  # plate map ---------------------------------------------------------------
  plate_df <- reactive({
    plate_layout(all_wells()) %>%
      left_join(well_status(), by = "position") %>%
      mutate(fill_group = if_else(included, sample_type, "excluded")) %>%
      filter(!is.na(row), !is.na(col))
  })

  output$plate_map <- renderPlot({
    df <- plate_df()
    validate(need(nrow(df) > 0,
                  "Well names could not be placed on a plate grid (expected names like A1 or A01)."))
    n_row <- max(df$row)
    n_col <- max(df$col)

    ggplot(df, aes(x = col, y = y)) +
      geom_tile(aes(fill = fill_group), colour = "grey20", width = 0.92, height = 0.92) +
      geom_text(aes(label = position), size = 4) +
      scale_fill_manual(values = plate_colours, name = NULL) +
      scale_x_continuous(breaks = seq_len(n_col), position = "top") +
      scale_y_continuous(breaks = -seq_len(n_row), labels = LETTERS[seq_len(n_row)]) +
      coord_equal() +
      theme_minimal(base_size = 16) +
      theme(panel.grid = element_blank(), axis.title = element_blank(),
            legend.position = "bottom")
  })

  brushed_wells <- reactive({
    b <- input$plate_brush
    if (is.null(b)) return(character(0))
    brushedPoints(plate_df(), b, xvar = "col", yvar = "y") %>% pull(position)
  })

  no_wells_warning <- function() {
    showNotification("Drag over some wells on the plate first.", type = "warning")
  }

  observeEvent(input$plate_include, {
    w <- brushed_wells()
    if (length(w) == 0) return(no_wells_warning())
    updateSelectizeInput(session, "wells_include",
                         selected = union(as.character(input$wells_include), w))
  })

  observeEvent(input$plate_exclude, {
    w <- brushed_wells()
    if (length(w) == 0) return(no_wells_warning())
    updateSelectizeInput(session, "wells_include",
                         selected = setdiff(as.character(input$wells_include), w))
  })

  # assign wells to one control type (and remove them from the others);
  # type = NULL removes them from every control list
  assign_control <- function(wells, type = NULL) {
    if (length(wells) == 0) return(no_wells_warning())
    for (t in names(control_inputs)) {
      id <- control_inputs[[t]]
      current <- as.character(input[[id]])
      new <- if (!is.null(type) && t == type) union(current, wells) else setdiff(current, wells)
      updateSelectizeInput(session, id, selected = new)
    }
    # controls are always analysed
    if (!is.null(type)) {
      updateSelectizeInput(session, "wells_include",
                           selected = union(as.character(input$wells_include), wells))
    }
  }

  observeEvent(input$plate_wt,     assign_control(brushed_wells(), "wt control"))
  observeEvent(input$plate_het,    assign_control(brushed_wells(), "het control"))
  observeEvent(input$plate_hom,    assign_control(brushed_wells(), "hom control"))
  observeEvent(input$plate_ntc,    assign_control(brushed_wells(), "NTC"))
  observeEvent(input$plate_unmark, assign_control(brushed_wells(), NULL))

  # analysed data -----------------------------------------------------------
  analysed <- reactive({
    validate(need(length(input$wells_include) > 0, "No wells selected for analysis."))
    data() %>%
      filter(position %in% input$wells_include) %>%
      left_join(dplyr::select(well_status(), position, sample_type), by = "position")
  })

  # peak regions ------------------------------------------------------------
  mut_region <- reactive({
    r <- list(xmin = input$mut_temp_min, xmax = input$mut_temp_max,
              ymin = input$mut_deriv_min, ymax = input$mut_deriv_max)
    req(!any(map_lgl(r, ~ is.null(.x) || is.na(.x))))
    r
  })

  wt_region <- reactive({
    r <- list(xmin = input$wt_temp_min, xmax = input$wt_temp_max,
              ymin = input$wt_deriv_min, ymax = input$wt_deriv_max)
    req(!any(map_lgl(r, ~ is.null(.x) || is.na(.x))))
    r
  })

  # copy the brushed box into the numeric inputs
  set_region <- function(prefix) {
    b <- input$melt_brush
    if (is.null(b)) {
      return(showNotification("Drag a box over the peak on the plot first.", type = "warning"))
    }
    updateNumericInput(session, paste0(prefix, "_temp_min"),  value = round(b$xmin, 1))
    updateNumericInput(session, paste0(prefix, "_temp_max"),  value = round(b$xmax, 1))
    updateNumericInput(session, paste0(prefix, "_deriv_min"), value = round(b$ymin, -2))
    updateNumericInput(session, paste0(prefix, "_deriv_max"), value = round(b$ymax, -2))
  }

  observeEvent(input$set_mut, set_region("mut"))
  observeEvent(input$set_wt,  set_region("wt"))

  output$myPlot <- renderPlot({
    df <- analysed()

    ggplot(df, aes(x = temp, y = deriv, group = position, colour = sample_type)) +
      geom_line(data = filter(df, sample_type == "sample")) +
      geom_line(data = filter(df, sample_type != "sample"), linewidth = 1) +
      region_rect(mut_region(), "red") +
      region_rect(wt_region(), "green") +
      scale_colour_manual(values = line_colours, name = NULL) +
      scale_y_continuous(labels = comma, breaks = breaks_width(2500)) +
      scale_x_continuous(limits = temp_window,
                         breaks = seq(temp_window[1], temp_window[2])) +
      theme(text = element_text(size = 18))
  })

  # genotype calls ------------------------------------------------------------
  genotypes <- reactive({
    call_genotypes(analysed(), wt_region(), mut_region()) %>%
      left_join(dplyr::select(well_status(), position, sample_type), by = "position") %>%
      mutate(
        expected   = unname(expected_genotype[sample_type]),
        control_ok = if_else(is.na(expected), NA, as.character(genotype) == expected)
      ) %>%
      arrange(match(position, all_wells()))
  })

  output$genotypeplot <- renderPlot({
    analysed() %>%
      left_join(dplyr::select(genotypes(), position, genotype), by = "position") %>%
      mutate(role = if_else(sample_type == "sample", "sample", "control")) %>%
      ggplot(aes(x = temp, y = deriv, group = position, colour = genotype, linetype = role)) +
      geom_line() +
      scale_colour_manual(values = genotype_colours, drop = FALSE) +
      scale_linetype_manual(values = c(sample = "solid", control = "22"), name = NULL) +
      scale_y_continuous(labels = comma, breaks = breaks_width(2500)) +
      scale_x_continuous(limits = temp_window,
                         breaks = seq(temp_window[1], temp_window[2])) +
      facet_wrap(~genotype, nrow = 1, drop = FALSE) +
      theme(text = element_text(size = 18))
  })

  output$control_table <- renderTable({
    ctrl <- genotypes() %>% filter(sample_type != "sample")
    validate(need(nrow(ctrl) > 0, "No control wells selected (set them in the Wells tab)."))
    ctrl %>%
      transmute(
        Well     = position,
        Control  = sample_type,
        Expected = expected,
        Called   = as.character(genotype),
        Result   = if_else(control_ok, "pass", "FAIL")
      )
  })

  output$downloadGeno <- downloadHandler(
    filename = function() paste0("genotypes_", Sys.Date(), ".csv"),
    content = function(file) write_csv(genotypes(), file)
  )
}

# Run the application
shinyApp(ui = ui, server = server)
