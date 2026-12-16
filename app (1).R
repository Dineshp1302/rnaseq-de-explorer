library(shiny)
library(bslib)
library(DESeq2)
library(DT)
library(plotly)
library(ggplot2)

options(shiny.maxRequestSize = 100 * 1024^2)

# ---------------------------- Colors ----------------------------
col_bg     <- "#12161F"   # page background
col_panel  <- "#1A202C"   # cards and plots
col_side   <- "#161B26"   # sidebar and header
col_input  <- "#1E2532"   # inputs
col_border <- "#2A3242"
col_text   <- "#E6EAF0"
col_muted  <- "#8A93A6"
col_accent <- "#5DA9E9"

status_colors <- c("Up" = "#E07A85", "Down" = "#7FD6D9", "Not significant" = "#3A4354")
group_colors  <- c("#7FD6D9", "#E8B53A", "#E07A85", "#A99BE0", "#7FC8A9", "#5DA9E9")

read_table_file <- function(path, name) {
  sep <- if (grepl("\\.(tsv|txt)$", name, ignore.case = TRUE)) "\t" else ","
  read.csv(path, sep = sep, row.names = 1, check.names = FALSE,
           stringsAsFactors = FALSE)
}

# ggplot theme for the dark plots
dark_plot_theme <- theme_minimal(base_size = 13) +
  theme(
    plot.background  = element_rect(fill = col_panel, color = NA),
    panel.background = element_rect(fill = col_panel, color = NA),
    panel.grid.major = element_line(color = col_border, linewidth = 0.3),
    panel.grid.minor = element_blank(),
    text       = element_text(color = "#C9D1DC"),
    axis.text  = element_text(color = col_muted),
    plot.title = element_text(color = col_text, face = "bold"),
    legend.background = element_rect(fill = col_panel, color = NA),
    legend.key        = element_rect(fill = col_panel, color = NA)
  )

# Convert ggplot to plotly with matching dark styling
dark_plotly <- function(p, tooltip = "text") {
  ggplotly(p, tooltip = tooltip) |>
    layout(
      paper_bgcolor = col_panel,
      plot_bgcolor  = col_panel,
      font = list(color = "#C9D1DC"),
      hoverlabel = list(bgcolor = "#232B3A", bordercolor = col_border,
                        font = list(color = "#FFFFFF"))
    ) |>
    config(displaylogo = FALSE)
}

# ---------------------------- Theme ----------------------------
app_theme <- bs_theme(
  version = 5,
  bg = col_bg,
  fg = col_text,
  primary = col_accent,
  secondary = "#2A3346",
  base_font = font_google("Inter"),
  heading_font = font_google("Inter")
) |>
  bs_add_rules(sprintf("
    .navbar.navbar-static-top { background-color: %3$s !important;
                                border-bottom: 1px solid %4$s; }
    .bslib-page-title { color: #F2F5F9 !important; font-weight: 600;
                        font-size: 1.25rem; }
    .bslib-sidebar-layout { --bslib-sidebar-bg: %3$s; --bslib-sidebar-fg: #C9D1DC;
                            border-color: %4$s !important; }
    .bslib-sidebar-layout > .main { background-color: %1$s; }
    .card { background-color: %2$s; border: 1px solid %4$s; border-radius: 14px; }
    .card-header { background-color: %2$s; border-bottom: 1px solid %4$s; }
    h5 { color: #F2F5F9; font-size: 0.95rem; font-weight: 600; }
    h6 { color: %6$s; font-weight: 500; }
    label, .control-label { color: #AEB6C4; font-weight: 400; }
    hr { border-color: %4$s; opacity: 1; }

    .nav-pills .nav-link { color: %6$s; border-radius: 999px; padding: 6px 16px; }
    .nav-pills .nav-link:hover { color: %7$s; }
    .nav-pills .nav-link.active { background-color: #2A3346; color: #FFFFFF; }

    .form-control, .form-select, .selectize-input, .input-group .form-control {
      background-color: %5$s !important; color: %7$s !important;
      border-color: %4$s !important; }
    .selectize-dropdown { background-color: %5$s; color: %7$s; border-color: %4$s; }
    .selectize-dropdown .active { background-color: #2A3346; color: #FFFFFF; }
    .btn-default, .btn-file { background-color: #232B3A; color: %7$s;
                              border-color: %4$s; }
    .btn-outline-secondary { color: #C9D1DC; border-color: %4$s; }
    .btn-outline-secondary:hover { background-color: #232B3A; color: #FFFFFF; }

    .irs--shiny .irs-line { background: %4$s; border-color: %4$s; }
    .irs--shiny .irs-bar { background: %8$s; border-color: %8$s; }
    .irs--shiny .irs-handle { background: %7$s; border-color: %8$s; }
    .irs--shiny .irs-single { background: %8$s; }
    .irs--shiny .irs-min, .irs--shiny .irs-max { background: #232B3A; color: %6$s; }
    .irs--shiny .irs-grid-text { color: #6B7488; }
    .irs--shiny .irs-grid-pol { background: %4$s; }

    table.dataTable, .dataTables_wrapper { color: #C9D1DC !important; }
    table.dataTable td, table.dataTable th { border-color: %4$s !important; }
    .dataTables_wrapper .dataTables_filter input,
    .dataTables_wrapper .dataTables_length select {
      background-color: %5$s; color: %7$s; border: 1px solid %4$s; }

    .shiny-notification { background-color: #232B3A; color: %7$s;
                          border: 1px solid %4$s; }
    .shiny-output-error-validation { color: %6$s; }
  ", col_bg, col_panel, col_side, col_border, col_input, col_muted, col_text, col_accent))

# ---------------------------- UI ----------------------------
ui <- page_sidebar(
  title = "RNA-seq Differential Expression Explorer",
  theme = app_theme,

  sidebar = sidebar(
    width = 330,
    h5("1. Load data"),
    fileInput("counts_file", "Count matrix (genes x samples)",
              accept = c(".csv", ".tsv", ".txt")),
    fileInput("samples_file", "Sample sheet (one row per sample)",
              accept = c(".csv", ".tsv", ".txt")),
    actionButton("load_example", "Use example data",
                 class = "btn-outline-secondary w-100"),
    hr(),
    h5("2. Set up comparison"),
    uiOutput("factor_ui"),
    uiOutput("level_ui"),
    actionButton("run", "Run DESeq2", class = "btn-primary w-100"),
    hr(),
    h5("3. Filter results"),
    sliderInput("padj_cut", "Adjusted p-value cutoff",
                min = 0.001, max = 0.2, value = 0.05, step = 0.001),
    sliderInput("lfc_cut", "|log2 fold change| cutoff",
                min = 0, max = 5, value = 1, step = 0.1),
    downloadButton("download", "Download significant genes", class = "w-100")
  ),

  navset_card_pill(
    nav_panel("Data",
              h6("Count matrix (first 10 rows)"), DTOutput("counts_preview"),
              br(),
              h6("Sample sheet"), DTOutput("samples_preview")),
    nav_panel("Volcano plot", plotlyOutput("volcano", height = "600px")),
    nav_panel("MA plot",      plotlyOutput("ma_plot", height = "600px")),
    nav_panel("PCA",          plotlyOutput("pca_plot", height = "600px")),
    nav_panel("Significant genes",
              uiOutput("summary_text"), DTOutput("results_table"))
  )
)

# -------------------------- Server --------------------------
server <- function(input, output, session) {

  rv <- reactiveValues(counts = NULL, samples = NULL)

  # Load count matrix
  observeEvent(input$counts_file, {
    df <- tryCatch(read_table_file(input$counts_file$datapath, input$counts_file$name),
                   error = function(e) NULL)
    if (is.null(df) || !all(vapply(df, is.numeric, logical(1)))) {
      showNotification("Count matrix must have gene IDs in the first column and only numbers elsewhere.",
                       type = "error", duration = 8)
      return()
    }
    m <- round(as.matrix(df))
    storage.mode(m) <- "integer"
    rv$counts <- m
  })

  # Load sample sheet
  observeEvent(input$samples_file, {
    df <- tryCatch(read_table_file(input$samples_file$datapath, input$samples_file$name),
                   error = function(e) NULL)
    if (is.null(df) || ncol(df) < 1) {
      showNotification("Sample sheet must have sample IDs in the first column and at least one group column.",
                       type = "error", duration = 8)
      return()
    }
    names(df) <- make.names(names(df))
    rv$samples <- df
  })

  # Example data
  observeEvent(input$load_example, {
    set.seed(42)
    dds_ex <- makeExampleDESeqDataSet(n = 2000, m = 8, betaSD = 1)
    rv$counts  <- counts(dds_ex)
    rv$samples <- data.frame(condition = as.character(dds_ex$condition),
                             row.names = colnames(dds_ex))
    showNotification("Example data loaded: 2,000 genes, 8 samples (groups A and B).",
                     type = "message")
  })

  # Previews
  output$counts_preview <- renderDT({
    validate(need(rv$counts, "Upload a count matrix or click 'Use example data'."))
    datatable(as.data.frame(head(rv$counts, 10)),
              options = list(scrollX = TRUE, dom = "t"))
  })

  output$samples_preview <- renderDT({
    validate(need(rv$samples, "Upload a sample sheet or click 'Use example data'."))
    datatable(rv$samples, options = list(scrollX = TRUE, dom = "t"))
  })

  # Comparison controls
  output$factor_ui <- renderUI({
    req(rv$samples)
    cols <- names(rv$samples)
    selectInput("factor", "Compare samples by", choices = cols,
                selected = if ("condition" %in% cols) "condition" else cols[1])
  })

  output$level_ui <- renderUI({
    req(rv$samples, input$factor)
    lv <- unique(as.character(rv$samples[[input$factor]]))
    validate(need(length(lv) >= 2, "This column needs at least two groups."))
    tagList(
      selectInput("ref", "Reference group (control)", choices = lv, selected = lv[1]),
      selectInput("trt", "Test group", choices = lv, selected = lv[2])
    )
  })

  # Run DESeq2
  de <- eventReactive(input$run, {
    req(rv$counts, rv$samples, input$factor, input$ref, input$trt)
    validate(need(input$ref != input$trt, "Choose two different groups to compare."))

    counts  <- rv$counts
    samples <- rv$samples
    shared  <- intersect(colnames(counts), rownames(samples))
    validate(need(length(shared) >= 4,
                  "Column names of the count matrix must match the sample IDs in the sample sheet (at least 4 samples)."))

    counts  <- counts[, shared, drop = FALSE]
    samples <- samples[shared, , drop = FALSE]
    samples[[input$factor]] <- relevel(factor(samples[[input$factor]]), ref = input$ref)

    result <- tryCatch({
      withProgress(message = "Running DESeq2", value = 0, {
        incProgress(0.2, detail = "Building dataset")
        dds <- DESeqDataSetFromMatrix(countData = counts, colData = samples,
                                      design = as.formula(paste("~", input$factor)))
        dds <- dds[rowSums(counts(dds)) >= 10, ]

        incProgress(0.3, detail = "Fitting model")
        dds <- DESeq(dds, quiet = TRUE)
        res <- results(dds, contrast = c(input$factor, input$trt, input$ref))

        incProgress(0.3, detail = "Transforming for PCA")
        vsd <- if (nrow(dds) >= 1000) vst(dds, blind = TRUE) else
               varianceStabilizingTransformation(dds, blind = TRUE)

        df <- as.data.frame(res)
        df$gene <- rownames(df)
        df <- df[!is.na(df$pvalue), ]
        df$padj[is.na(df$padj)] <- 1

        list(df = df, vsd = vsd, factor = input$factor,
             ref = input$ref, trt = input$trt)
      })
    }, error = function(e) {
      showNotification(paste("DESeq2 failed:", conditionMessage(e)),
                       type = "error", duration = NULL)
      NULL
    })
    req(result)
    result
  })

  # Apply cutoffs
  annotated <- reactive({
    df <- de()$df
    sig <- df$padj < input$padj_cut
    df$status <- "Not significant"
    df$status[sig & df$log2FoldChange >=  input$lfc_cut] <- "Up"
    df$status[sig & df$log2FoldChange <= -input$lfc_cut] <- "Down"
    df$status <- factor(df$status, levels = names(status_colors))
    df$hover <- paste0("<b>", df$gene, "</b>",
                       "<br>log2FC: ", round(df$log2FoldChange, 2),
                       "<br>padj: ", signif(df$padj, 3),
                       "<br>baseMean: ", round(df$baseMean, 1))
    df
  })

  sig_genes <- reactive({
    df <- annotated()
    df <- df[df$status != "Not significant",
             c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj", "status")]
    df[order(df$padj), ]
  })

  # Volcano plot
  output$volcano <- renderPlotly({
    df <- annotated()
    df$neglog10 <- -log10(pmax(df$padj, 1e-300))
    p <- ggplot(df, aes(log2FoldChange, neglog10, color = status, text = hover)) +
      geom_point(alpha = 0.75, size = 1.5) +
      geom_vline(xintercept = c(-input$lfc_cut, input$lfc_cut),
                 linetype = "dashed", color = "#4A5568") +
      geom_hline(yintercept = -log10(input$padj_cut),
                 linetype = "dashed", color = "#4A5568") +
      scale_color_manual(values = status_colors, drop = FALSE) +
      labs(title = paste(de()$trt, "vs", de()$ref),
           x = "log2 fold change", y = "-log10 adjusted p-value", color = NULL) +
      dark_plot_theme
    dark_plotly(p)
  })

  # MA plot
  output$ma_plot <- renderPlotly({
    df <- annotated()
    p <- ggplot(df, aes(baseMean, log2FoldChange, color = status, text = hover)) +
      geom_point(alpha = 0.75, size = 1.5) +
      geom_hline(yintercept = 0, color = "#4A5568") +
      scale_x_log10() +
      scale_color_manual(values = status_colors, drop = FALSE) +
      labs(x = "Mean normalized count (log scale)", y = "log2 fold change", color = NULL) +
      dark_plot_theme
    dark_plotly(p)
  })

  # PCA
  output$pca_plot <- renderPlotly({
    pca <- plotPCA(de()$vsd, intgroup = de()$factor, returnData = TRUE)
    pct <- round(100 * attr(pca, "percentVar"))
    p <- ggplot(pca, aes(PC1, PC2, color = group, text = name)) +
      geom_point(size = 5, alpha = 0.9) +
      scale_color_manual(values = group_colors) +
      labs(x = paste0("PC1 (", pct[1], "% variance)"),
           y = paste0("PC2 (", pct[2], "% variance)"),
           color = de()$factor) +
      dark_plot_theme
    dark_plotly(p, tooltip = c("text", "colour"))
  })

  # Summary and table
  output$summary_text <- renderUI({
    df <- annotated()
    p(strong(sum(df$status == "Up"), style = "color:#E07A85;"), " genes up and ",
      strong(sum(df$status == "Down"), style = "color:#7FD6D9;"), " genes down in ",
      de()$trt, " vs ", de()$ref,
      " (padj < ", input$padj_cut, ", |log2FC| \u2265 ", input$lfc_cut, ").")
  })

  output$results_table <- renderDT({
    datatable(sig_genes(), rownames = FALSE,
              options = list(pageLength = 15, scrollX = TRUE)) |>
      formatRound(c("baseMean", "log2FoldChange", "lfcSE"), 3) |>
      formatSignif(c("pvalue", "padj"), 3)
  })

  # Download
  output$download <- downloadHandler(
    filename = function() paste0("DE_", de()$trt, "_vs_", de()$ref, "_", Sys.Date(), ".csv"),
    content  = function(file) write.csv(sig_genes(), file, row.names = FALSE)
  )
}

shinyApp(ui, server)
