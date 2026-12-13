library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
features <- data.frame(seq_id = c("A", "B"), feature_id = c("g1", "g2"),
                       start = c(60, 12), end = c(75, 20), strand = c("+", "-"))
hit <- data.frame(seq_id = "A", start = 20, end = 40,
                  seq_id2 = "B", start2 = 30, end2 = 50)
collection <- ggchord_data(reference, features = list(genes = features),
                           links = list(matches = hit))
collection$features$genes[, c("seq_id", "feature_id", "start", "end", "strand")]
