library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
features <- data.frame(accver = c("A", "B"), feature_id = c("g1", "g2"),
                       start = c(60, 12), end = c(75, 20), strand = c("+", "-"))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)
collection <- ggchord_data(reference, features = list(genes = features),
                           links = list(matches = hit))
collection$features$genes[, c("accver", "feature_id", "start", "end", "strand")]
