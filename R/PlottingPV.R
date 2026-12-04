#' Visualization of a initial RE meta-tree with frequency coloring
#'
#' Plot function for a \code{REmrt} object. The plot shows the initial tree
#' result of \code{REmrt} with the nodes being colored based on how often they
#' appear as nodes in the amount of iterations given.
#' The plot function uses the plot method from the package \pkg{ggplot2}
#'
#' For categorical variables we recommend to use short names for levels to
#' avoid overlapping labels at split points.
#' @param x A REmrt object.
#' @param iter Amount of iterations for frequency check.
#' @param c.pruning The pruning strictness value (used in the c * SD rule in the pruning process)
#' @param which indicates which PV plot to produce. 1 = node frequency, 2 = node frequency (interactive), 3 = terminal node frequency.
#' @param ... Additional arguments to pass.
#' @return A plot visualizing an RE meta-tree with node frequencies.
#'
#' @references Bresser, Madelief (2025). Exploring and Communicating the Pruning Variability of Decision Trees Caused by Cross-Validation. URL: ttps://hdl.handle.net/1887/4258557
#'
#' @examples
#' \dontrun{
#' #Load the data
#' data("dat.BCT2009")
#'
#' #Run the model
#' set.seed(12345)
#' REtree <- REmrt(g ~ T1 + T2+ T4 +T25, vi = vi, data = dat.BCT2009, c.pruning = 0)
#'
#' #Plot the PV plots. This step will take a few minutes.
#' #The more iterations you ask for, the more time it will take.
#' PLOT_PV_BCT<-plotPV(REtree, iter = 10, c.pruning = 0)
#' PLOT_PV_BCT$plot1
#' PLOT_PV_BCT$plot2
#' PLOT_PV_BCT$plot3
#' }
#'
#' @import ggplot2
#' @import gridExtra
#' @import visNetwork
#' @importFrom htmlwidgets prependContent onRender
#' @importFrom htmltools tags
#' @importFrom magrittr %>%
#' @export
plotPV <- function(x, iter = 10, c.pruning = 0, which = NULL, ...){

  if(!is.null(which)){
    if(!which%in%c(1,2,3)){
    stop("which should be either NULL or 1, 2, or 3.")
    }
  }

  if(iter < 10){
    stop("Iter must be equal to or larger than 10.")
  }

  test_model <- x
  environment(test_model$formula) <- environment()
  n_iterations <- iter
  node_frequencies1 <- numeric(0)
  node_frequenciesTN <- numeric(0)
  node_frequenciesI <- numeric(0)

  # Looping for the multiple iterations:
  for (i in 1:n_iterations) {

    # Training a new model using the same formula, vi and data:
    new_model <- REmrt(test_model$formula, data = test_model$data, vi = test_model$data$`(vi)`, c.pruning = c.pruning)

    # Building the tree and tracking nodes:
    fnodes <- computetable(new_model)

    # Extracting all nodes (split and terminal nodes) from the tree:
    all_nodes <- fnodes$leaf

    # Extracting terminal nodes from the tree:
    inx.term <- !(fnodes$leaf %in% fnodes$pleaf)
    terminal_nodes <- fnodes$leaf[inx.term]

    # Updating the frequency of the nodes:
    node_frequencies1 <- c(node_frequencies1, all_nodes)

    # Updating the frequency of the terminal nodes:
    node_frequenciesTN <- c(node_frequenciesTN, terminal_nodes)

    node_frequenciesI <- c(node_frequenciesI, fnodes$leaf)
  }





  if(!is.null(which)){

    if(which == 1){
      plotPV1(x, iter, c.pruning, node_frequencies1)
    } else if(which == 2){
      plotPVTN(x, iter, c.pruning, node_frequenciesTN)
    } else if(which == 3){
      plotPVI(x, iter, c.pruning, node_frequenciesI)
    }

  }else{

    # repeat {
    #   # Ask user for plot type
    #   plot_type <- tryCatch(
    #     readline(prompt = "Enter plot type (1, 2, or 3) or ESC to quit: "),
    #     interrupt = function(e) return("exit")  # Catch ESC
    #   )
    #
    #   if (plot_type == "exit" || plot_type == "") {
    #     message("Exiting function.")
    #     break
    #   }
    #
    #   switch(plot_type,
    #          "1" = {
    #            plotPV1(x, iter, c.pruning, node_frequencies1)
    #          },
    #          "2" = {
    #            plotPVTN(x, iter, c.pruning, node_frequenciesTN)
    #          },
    #          "3" = {
    #            plotPVI(x, iter, c.pruning, node_frequenciesI)
    #          },
    #          {
    #            message("Invalid choice. Use: '1', '2', or '3'.")
    #          }
    #   )
    # }

    plot1<- plotPV1(x, iter, c.pruning, node_frequencies1)
    plot2<- plotPVTN(x, iter, c.pruning, node_frequenciesTN)
    plot3<- plotPVI(x, iter, c.pruning, node_frequenciesI)

    return(list(plot1 = plot1, plot2 = plot2, plot3 = plot3))




  }


}



plotPV1 <- function(x, iter = 10, c.pruning = 0, node_frequencies){

  # test_model <- x
  # environment(test_model$formula) <- environment()
  # n_iterations <- iter
  # node_frequencies <- numeric(0)
  #
  # if(iter < 10){
  #   stop("Iter must be equal to or larger than 10.")
  # }
  #
  # # Looping for the multiple iterations:
  # for (i in 1:n_iterations) {
  #
  #   # Training a new model using the same formula, vi and data:
  #   new_model <- REmrt(test_model$formula, data = test_model$data, vi = test_model$data$`(vi)`, c.pruning = c.pruning)
  #
  #   # Building the tree and tracking nodes:
  #   fnodes <- computetable(new_model)
  #
  #   # Extracting all nodes (split and terminal nodes) from the tree:
  #   all_nodes <- fnodes$leaf
  #
  #   # Updating the frequency of the nodes:
  #   node_frequencies <- c(node_frequencies, all_nodes)
  # }

  # Converting the frequency vector into a data frame:
  node_frequency_df <- as.data.frame(table(node_frequencies))

  # Computing the full intitial tree table:
  nodes <- computetableIT(x)

  # Merging the frequency column with the initial tree table:
  merged_nodes <- merge(nodes, node_frequency_df,
                        by.x = "leaf", by.y = "node_frequencies",
                        all.x = TRUE)

  # Replace NAs in the frequency column with 0 for nodes without frequency:
  merged_nodes$Freq[is.na(merged_nodes$Freq)] <- 0

  nodes <- merged_nodes

  # Using the transparent theme of ggplot2:
  transparent_theme <- theme(
    axis.line = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    # legend.position="none",
    panel.background = element_blank(),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank()
  )

  transparent_theme2 <- theme(
    #axis.line = element_blank(),
    axis.text.x = element_blank(),
    #axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    # legend.position="none",
    panel.background = element_blank(),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank()
  )

  config.leaf_width_scale <- 0.9

  # Find the good size for the ovals representing nodes
  # half of the minimun distance between adjacent node centroids:
  x.scale <- config.leaf_width_scale / 2 *
    min(sapply(split(nodes[-1, ]$x,f =nodes[-1, ]$y), function(x) min(diff(sort(x)))))
  y.scale <- x.scale*diff(range(nodes$y))/diff(range(nodes$x))

  # Defining the bins and labels:
  num_intervals <- 5
  breaks <- ceiling(seq(0, iter, length.out = num_intervals + 1))
  breaks[length(breaks)] <- iter

  labels <- vector("character", length(breaks) - 1)

  for(i in 1:(length(breaks)-1)) {
    if(i == 1){
      labels[i] <- paste0(breaks[i], "-", breaks[i+1])
    } else{
      labels[i] <- paste0(breaks[i] + 1, "-", breaks[i+1])

    }
  }

  # Adding the frequency bins to nodes data:
  nodes$freq_bin <- cut(
    nodes$Freq,
    breaks = breaks,
    labels = labels,
    include.lowest = TRUE,
    right = FALSE
  )

  nodes$freq_bin <- factor(nodes$freq_bin, levels = labels)

  # Building the plot:
  vis <- ggplot()

  # Adding lines first:
  for(i in 1:nrow(nodes)){
    node <- nodes[i, ]
    # Skipping root:
    if(node$pleaf == 0){
      next
    }
    parent = nodes[nodes$leaf == node$pleaf, ]
    data_line = data.frame(x = c(node$x, parent$x),
                           y = c(node$y, parent$y))
    vis <- vis + geom_line(data = data_line, aes(.data$x, .data$y), color = "black")
  }

  config.branch_text_left_dx = -0.2
  config.branch_text_right_dx = 0.2
  config.branch_text_left = "Yes"
  config.branch_text_right = "No"
  config.branch_text_size = 3

  config.leaf_oval_ratio = 1.3
  config.leaf_text_size = 3

  config.split_text_dy = -0.33
  config.split_text_size = 3
  config.split_label = TRUE

  # Customizing the leaf text:
  for (i in 1:nrow(nodes)) {
    node <- nodes[i, ]
    parent = nodes[nodes$leaf == node$pleaf,]
    text_color <- ifelse(
      node$Freq/iter > 0.4, "white",  # Darker blues get white text
      "black"  # Lighter colors get black text
    )

    # Adding nodes:
    vis <- oval_draw(vis, node$x, node$y, config.leaf_oval_ratio, x.scale,
                     y.scale, frequency = node$freq_bin, iter) +
      geom_text(
        data = data.frame(x = node$x, y = node$y),
        aes(.data$x, .data$y),
        label = paste("K =", node$leaf.no),
        size = config.leaf_text_size,
        color = text_color  # Dynamically set text color
      )

    # The height difference between two levels is used as a baseline

    h = 1

    # Adding split conditions in case it's a splitting node:
    if(!is.na(node$split)){
      dy <- h * config.split_text_dy
      data_text = data.frame(x = node$x, y = node$y + dy)
      show_text = ifelse(config.split_label, geom_label, geom_text)
      vis <- vis +
        show_text(
          data = data_text,
          aes(.data$x, .data$y),
          label = encodeHtml(node$split),
          size = config.split_text_size
        )
    }


    # Adding `yes/no`` text in branch lines:

    # Calculating offset of text, to avoid overlapping lines of branch:
    dx = h * ifelse(node$leaf %% 2 == 0,
                    config.branch_text_left_dx,
                    config.branch_text_right_dx)
    data_text = data.frame(x = (node$x + parent$x) / 2 + dx,
                           y = (node$y + parent$y) / 2)
    vis <- vis +
      geom_text(
        data = data_text,
        aes(.data$x, .data$y),
        label = ifelse(
          node$leaf %% 2 == 0,
          config.branch_text_left,
          config.branch_text_right
        ),
        size = config.branch_text_size
      )
  }

  # Generating 5 distinct colors:
  color_palette <- c("#ffffcc", "#ffcc8a", "#87a6b5", "#3e7fb1", "#003366")

  vis <- vis + scale_fill_manual(
    values = setNames(color_palette, labels),
    name = "Node Frequency",
    breaks = labels,
    limits = labels,
    drop = FALSE,
    guide = guide_legend(reverse = TRUE)) +
    transparent_theme +
    labs(
      title = "Meta-CART Node Pruning Variability Analysis",
      subtitle = paste("Frequency of node appearances across", iter, "iterations")
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11)
    )

  print(vis)

}




plotPVTN <- function(x, iter = 10, c.pruning = 0, node_frequencies){

  # test_model <- x
  # environment(test_model$formula) <- environment()
  # n_iterations <- iter
  # node_frequencies <- numeric(0)
  #
  # if(iter < 10){
  #   stop("Iter must be equal to or larger than 10.")
  # }
  #
  # # Looping for the multiple iterations:
  # for (i in 1:n_iterations) {
  #
  #   # Training a new model using the same formula, vi and data:
  #   new_model <- REmrt(test_model$formula, data = test_model$data, vi = test_model$data$`(vi)`, c.pruning = c.pruning)
  #
  #   # Building the tree and tracking nodes:
  #   fnodes <- computetable(new_model)
  #
  #   # Extracting terminal nodes from the tree:
  #   inx.term <- !(fnodes$leaf %in% fnodes$pleaf)
  #   terminal_nodes <- fnodes$leaf[inx.term]
  #
  #   # Updating the frequency of the nodes:
  #   node_frequencies <- c(node_frequencies, terminal_nodes)
  # }

  # Converting the frequency vector into a data frame:
  node_frequency_df <- as.data.frame(table(node_frequencies))

  # Computing the full intitial tree table:
  nodes <- computetableIT(x)

  # Merging the frequency column with the initial tree table:
  merged_nodes <- merge(nodes, node_frequency_df,
                        by.x = "leaf", by.y = "node_frequencies",
                        all.x = TRUE)

  # Replace NAs in the frequency column with 0 for nodes without frequency:
  merged_nodes$Freq[is.na(merged_nodes$Freq)] <- 0

  nodes <- merged_nodes

  # Using the transparent theme of ggplot2:
  transparent_theme <- theme(
    axis.line = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    # legend.position="none",
    panel.background = element_blank(),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank()
  )

  transparent_theme2 <- theme(
    #axis.line = element_blank(),
    axis.text.x = element_blank(),
    #axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    # legend.position="none",
    panel.background = element_blank(),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank()
  )

  config.leaf_width_scale <- 0.9

  # Find the good size for the ovals representing nodes
  # half of the minimun distance between adjacent node centroids:
  x.scale <- config.leaf_width_scale / 2 *
    min(sapply(split(nodes[-1, ]$x,f =nodes[-1, ]$y), function(x) min(diff(sort(x)))))
  y.scale <- x.scale*diff(range(nodes$y))/diff(range(nodes$x))

  # Defining the bins and labels:
  num_intervals <- 5
  breaks <- ceiling(seq(0, iter, length.out = num_intervals + 1))
  breaks[length(breaks)] <- iter

  labels <- vector("character", length(breaks) - 1)

  for(i in 1:(length(breaks)-1)) {
    if(i == 1){
      labels[i] <- paste0(breaks[i], "-", breaks[i+1])
    } else{
      labels[i] <- paste0(breaks[i] + 1, "-", breaks[i+1])

    }
  }

  # Adding the frequency bins to nodes data:
  nodes$freq_bin <- cut(
    nodes$Freq,
    breaks = breaks,
    labels = labels,
    include.lowest = TRUE,
    right = FALSE
  )

  nodes$freq_bin <- factor(nodes$freq_bin, levels = labels)

  # Building the plot:
  vis <- ggplot()

  # Adding lines first:
  for(i in 1:nrow(nodes)){
    node <- nodes[i, ]
    # Skipping root:
    if(node$pleaf == 0){
      next
    }
    parent = nodes[nodes$leaf == node$pleaf, ]
    data_line = data.frame(x = c(node$x, parent$x),
                           y = c(node$y, parent$y))
    vis <- vis + geom_line(data = data_line, aes(.data$x, .data$y), color = "black")
  }

  config.branch_text_left_dx = -0.2
  config.branch_text_right_dx = 0.2
  config.branch_text_left = "Yes"
  config.branch_text_right = "No"
  config.branch_text_size = 3

  config.leaf_oval_ratio = 1.3
  config.leaf_text_size = 3

  config.split_text_dy = -0.33
  config.split_text_size = 3
  config.split_label = TRUE

  # Customizing the leaf text:
  for (i in 1:nrow(nodes)) {
    node <- nodes[i, ]
    parent = nodes[nodes$leaf == node$pleaf,]
    text_color <- ifelse(
      node$Freq/iter > 0.4, "white",  # Darker blues get white text
      "black"  # Lighter colors get black text
    )

    # Adding nodes:
    vis <- oval_draw(vis, node$x, node$y, config.leaf_oval_ratio, x.scale,
                     y.scale, frequency = node$freq_bin, iter) +
      geom_text(
        data = data.frame(x = node$x, y = node$y),
        aes(.data$x, .data$y),
        label = paste("K =", node$leaf.no),
        size = config.leaf_text_size,
        color = text_color  # Dynamically set text color
      )

    # The height difference between two levels is used as a baseline

    h = 1

    # Adding split conditions in case it's a splitting node:
    if(!is.na(node$split)){
      dy <- h * config.split_text_dy
      data_text = data.frame(x = node$x, y = node$y + dy)
      show_text = ifelse(config.split_label, geom_label, geom_text)
      vis <- vis +
        show_text(
          data = data_text,
          aes(.data$x, .data$y),
          label = encodeHtml(node$split),
          size = config.split_text_size
        )
    }


    # Adding `yes/no`` text in branch lines:

    # Calculating offset of text, to avoid overlapping lines of branch:
    dx = h * ifelse(node$leaf %% 2 == 0,
                    config.branch_text_left_dx,
                    config.branch_text_right_dx)
    data_text = data.frame(x = (node$x + parent$x) / 2 + dx,
                           y = (node$y + parent$y) / 2)
    vis <- vis +
      geom_text(
        data = data_text,
        aes(.data$x, .data$y),
        label = ifelse(
          node$leaf %% 2 == 0,
          config.branch_text_left,
          config.branch_text_right
        ),
        size = config.branch_text_size
      )
  }

  # Generating 5 distinct colors:
  color_palette <- c("#ffffcc", "#ffcc8a", "#87a6b5", "#3e7fb1", "#003366")

  # Applying the color to the plot:
  vis <- vis + scale_fill_manual(
    values = setNames(rev(color_palette), rev(labels)),
    name = "Terminal Node \nFrequency",
    breaks = labels,
    limits = labels,
    drop = FALSE,
    guide = guide_legend(reverse = TRUE)) +
    transparent_theme +
    labs(
      title = "Meta-CART Terminal Node Pruning Variability Analysis",
      subtitle = paste("Frequency of terminal node appearances across", iter, "iterations")
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11)
    )

  print(vis)

}








plotPVI <- function(x, iter = 10, c.pruning = 0, node_frequencies) {

  # # Loading visNetwork package with silent installation if missing:
  # if (!requireNamespace("visNetwork", quietly = TRUE)) install.packages("visNetwork")
  #
  # library(visNetwork)
  #
  # environment(x$formula) <- environment()

  # Function to calculate node stability across iterations:
  compute_node_stability <- function(x, node_frequencies) {
    # node_frequencies <- numeric(0)
    #
    # Running the models for all iterations:
    # for(i in 1:iter) {
    #
    #   # Fitting a model with same parameters:
    #   new_model <- REmrt(x$formula, data = x$data, vi = x$data$`(vi)`, c.pruning = c.pruning)
    #
    #   # Extracting node information from fitted model by computing the table:
    #   fnodes <- computetable(new_model)
    #   node_frequencies <- c(node_frequencies, fnodes$leaf)
    #
    # }

    # Converting into a dataframe:
    node_frequency_df <- as.data.frame(table(node_frequencies))

    # Getting the node structure table of the initial tree:
    nodes <- computetableIT(x)

    # Merging frequencies with the initial tree table:
    merged_nodes <- merge(nodes, node_frequency_df,
                          by.x = "leaf", by.y = "node_frequencies",
                          all.x = TRUE)

    # Giving a 0 frequency to nodes that did not appear during the iterations:
    merged_nodes$Freq[is.na(merged_nodes$Freq)] <- 0

    list(nodes = merged_nodes)

  }

  # Calculating the node depth:
  calculate_node_depth <- function(leaf_ids, parent_ids) {
    depths <- rep(0, length(leaf_ids))

    # Iteratively determine depths until no changes:
    changed <- TRUE
    while(changed) {
      changed <- FALSE
      for (i in seq_along(leaf_ids)) {
        # Root node handling:
        if (parent_ids[i] == 0) {
          new_depth <- 0
        } else {
          # Finding parent and calculating depth:
          parent_index <- which(leaf_ids == parent_ids[i])
          if (length(parent_index) == 0) next
          new_depth <- depths[parent_index] + 1
        }

        # Updating depth if changed:
        if (new_depth > depths[i]) {
          depths[i] <- new_depth
          changed <- TRUE
        }
      }
    }
    return(depths)
  }

  # Calculating the node positions for visualization:
  calculate_tree_layout <- function(nodes, l_spacing, n_spacing) {
    nodes$depth <- calculate_node_depth(nodes$leaf, nodes$pleaf)

    depths <- unique(nodes$depth)
    x_pos <- numeric(nrow(nodes))
    y_pos <- numeric(nrow(nodes))

    # Position nodes horizontally centered at each level:
    for (d in depths) {
      idx <- which(nodes$depth == d)
      n_nodes <- length(idx)
      x_pos[idx] <- seq(from = -(n_nodes - 1)/2 * n_spacing,
                        to = (n_nodes - 1)/2 * n_spacing,
                        length.out = n_nodes)
      y_pos[idx] <- -d * l_spacing
    }

    data.frame(leaf = nodes$leaf, x_pos = x_pos, y_pos = y_pos)
  }

  # Computing the stability:
  stability_data <- compute_node_stability(x, node_frequencies) #compute_node_stability(x, iter)
  nodes <- stability_data$nodes

  # Merging position data with node information:
  node_positions <- calculate_tree_layout(nodes, 150, 100)
  nodes <- merge(nodes, node_positions, by = "leaf")

  # Configure node properties for visualization:
  nodes$id <- nodes$leaf

  # Label nodes with split rules or leaf number:
  nodes$label <- ifelse(is.na(nodes$split),
                        paste("K =", nodes$leaf.no),
                        nodes$split)
  # Tooltip content:
  nodes$title <- paste0(
    "<b>Studies:</b> ", nodes$leaf.no, "<br>",
    "<b>Retention:</b> ", nodes$Freq, "/", iter, " (", round(nodes$Freq/iter*100,1), "%)"
  )

  # Coloring nodes based on the frequency:
  nodes$value <- nodes$Freq
  nodes$group <- ifelse(is.na(nodes$split), "Leaf", "Split")
  nodes$color.background <- ifelse(
    nodes$Freq/iter >= 0.8, "#003366",
    ifelse(nodes$Freq/iter >= 0.6, "#3e7fb1",
           ifelse(nodes$Freq/iter >= 0.4, "#87a6b5",
                  ifelse(nodes$Freq/iter >= 0.2, "#ffcc8a",
                         "#ffffcc"
                  )
           )
    )
  )

  nodes$color.border <- "#2B2B2B"

  # Coloring the text based on color background:
  nodes$font.color <- ifelse(
    nodes$Freq/iter >= 0.4, "white",  # Darker blues get white text
    "black"  # Lighter colors get black text
  )

  nodes$font.size <- ifelse(is.na(nodes$split), 16, 14)
  nodes$shape <- ifelse(is.na(nodes$split), "box", "ellipse")
  nodes$level <- calculate_node_depth(nodes$leaf, nodes$pleaf)
  nodes$fixed <- TRUE
  nodes$size <- ifelse(is.na(nodes$split), 35, 30)

  # Creating edge properties:
  edges <- data.frame(
    from = nodes$pleaf[nodes$pleaf != 0],
    to = nodes$leaf[nodes$pleaf != 0],
    label = ifelse(nodes$leaf[nodes$pleaf != 0] %% 2 == 0, "Yes", "No"),
    font.size = 14,
    font.color = "black",
    color = "#7F7F7F",
    width = 2,
    arrows = "to",
    smooth = FALSE
  )

  # Creating the final visualization:
  visNetwork(nodes, edges) %>%

    # Adding the title:
    prependContent(
      tags$div(
        style = "text-align: center; font-size: 12pt; font-weight: bold; margin: 0 auto;",
        "Meta-CART Node Pruning Variability Analysis"
      )
    ) %>%

    # Adding the subtitle:
    prependContent(
      tags$div(
        style = "text-align: center; font-size: 10pt; margin: 10px auto 20px;",
        paste("Percentage of nodes appearing across", iter, "iterations")
      )
    ) %>%

    # Setting the layout:
    visHierarchicalLayout(direction = "UD",
                          levelSeparation = 150,
                          nodeSpacing = 100) %>%

    visNodes(size = nodes$size) %>%

    visEdges(arrows = "to") %>%

    # Creating the legend:
    prependContent(
      tags$div(
        id = "customLegend",
        style = "
          position: absolute;
          top: 60px;
          right: 40px;
          background: white;
          padding: 8px 10px;
          border: 1px solid #ccc;
          border-radius: 6px;
          font-size: 10pt;
          box-shadow: 1px 1px 4px rgba(0,0,0,0.3);
          cursor: move;
          z-index: 1000;
          width: 120px;
          height: auto;
          transform-origin: top right;
          transition: transform 0.1s ease;
        ",
        tags$b(style = "font-size: 11pt;", "Retention Rate"),
        tags$div(style = "margin-top: 5px;",
                            tags$span(style = "background: #003366; color: white;", "Very High (b	%80%)")
        ),
        tags$div(style = "margin-top: 5px;",
                            tags$span(style = "background: #3e7fb1; color: white;", "High (60-79%)")
        ),
        tags$div(style = "margin-top: 5px;",
                            tags$span(style = "background: #87a6b5; color: white;", "Medium (40-59%)")
        ),
        tags$div(style = "margin-top: 5px;",
                            tags$span(style = "background: #ffcc8a; color: black;", "Low (20-39%)")
        ),
        tags$div(style = "margin-top: 5px;",
                            tags$span(style = "background: #ffffcc; color: black;", "Very Low (<20%)")
        )
      )
    ) %>%

    # Making the legend movable and resizable:
    onRender("
      function(el) {
        // Load interact.js for drag and wheel handling
        var script = document.createElement('script');
        script.src = 'https://cdn.jsdelivr.net/npm/interactjs@1.10.11/dist/interact.min.js';
        script.onload = function() {
          var legend = document.getElementById('customLegend');
          var scale = 1;

          // Make draggable
          interact(legend).draggable({
            onmove: function(event) {
              legend.style.top = (legend.offsetTop + event.dy) + 'px';
              legend.style.left = (legend.offsetLeft + event.dx) + 'px';
            }
          });

          // Handle wheel events for scaling
          legend.addEventListener('wheel', function(e) {
            e.preventDefault();
            e.stopPropagation();

            // Calculate new scale (min 0.5x, max 2x)
            const delta = e.deltaY > 0 ? 0.9 : 1.1;
            scale = Math.min(Math.max(0.5, scale * delta), 2);

            // Apply scaling transform
            legend.style.transform = `scale(${scale})`;

            // Adjust position to maintain top-right anchor
            const rect = legend.getBoundingClientRect();
            legend.style.right = `${window.innerWidth - rect.right}px`;
            legend.style.top = `${rect.top}px`;
          });
        };
        document.head.appendChild(script);

        // Prevent default wheel behavior on legend
        document.getElementById('customLegend').addEventListener('wheel', function(e) {
          e.stopPropagation();
        });
      }
    ") %>%

    # Adding interaction options:
    visOptions(highlightNearest = list(enabled = TRUE, hover = TRUE),
               nodesIdSelection = FALSE) %>%

    visInteraction(dragNodes = FALSE,
                   dragView = TRUE,
                   zoomView = TRUE) %>%

    visPhysics(hierarchicalRepulsion = list(nodeDistance = 100 * 2))

}


