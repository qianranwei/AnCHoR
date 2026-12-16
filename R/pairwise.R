anchor_pairwise_search <- function(BBB, XX, fit) {
  max_updates <- 10L
  neighbors <- 8L
  tolerance <- 1e-10
  m <- nrow(fit$U)
  classes <- ncol(fit$U)
  S <- BBB / 2

  # Keep an undirected pair when either anchor ranks the other among its
  # strongest positive off-diagonal connections.
  linked <- lapply(seq_len(m), function(i) {
    column <- S[, i]
    column[i] <- 0
    positive <- which(column > 0)
    head(positive[order(column[positive], decreasing = TRUE, method = "radix")],
         neighbors)
  })
  from <- rep(seq_len(m), lengths(linked))
  to <- as.integer(unlist(linked, use.names = FALSE))
  pairs <- unique(cbind(pmin(from, to), pmax(from, to)))
  i <- pairs[, 1L]
  j <- pairs[, 2L]
  diagonal <- XX[i] + XX[j]
  interaction <- 2 * S[pairs]

  root <- function(x) sqrt(pmax(x, 0))
  objective <- function(U) sum(root(colSums(U * (S %*% U))))
  trace <- objective(fit$U)
  iterations <- fit$iter
  swaps <- 0L
  joint_moves <- 0L

  for (step in seq_len(max_updates)) {
    if (length(i) == 0L || classes < 2L) break
    U <- fit$U
    H <- S %*% U
    Q <- colSums(U * H)
    counts <- colSums(U)
    p <- fit$label[i]
    q <- fit$label[j]
    same <- p == q

    ip <- H[cbind(i, p)]
    jq <- H[cbind(j, q)]
    remove_i <- XX[i] - 2 * ip
    remove_j <- XX[j] - 2 * jq
    old_p <- root(Q[p])
    old_q <- root(Q[q])

    swap_gain <- root(Q[p] + 2 * (H[cbind(j, p)] - ip) + diagonal - interaction) +
      root(Q[q] + 2 * (H[cbind(i, q)] - jq) + diagonal - interaction) -
      old_p - old_q
    swap_gain[same] <- -Inf
    selected <- which.max(swap_gain)
    best_gain <- swap_gain[selected]
    destination <- 0L

    # A joint move preserves every occupied class, matching the existing
    # single-coordinate rule that protects the last member of a class.
    can_move <- ifelse(same, counts[p] > 2L, counts[p] > 1L & counts[q] > 1L)
    remove_gain <- root(Q[p] + remove_i) - old_p + root(Q[q] + remove_j) - old_q
    remove_gain[same] <-
      root((Q[p] + remove_i + remove_j + interaction)[same]) - old_p[same]
    for (k in seq_len(classes)) {
      gain <- remove_gain + root(Q[k] + 2 * (H[i, k] + H[j, k]) +
                                  diagonal + interaction) - root(Q[k])
      gain[!can_move | k == p | k == q] <- -Inf
      candidate <- which.max(gain)
      if (gain[candidate] > best_gain) {
        selected <- candidate
        best_gain <- gain[candidate]
        destination <- k
      }
    }
    if (best_gain <= tolerance) break

    rows <- c(i[selected], j[selected])
    labels <- if (destination == 0L) c(q[selected], p[selected]) else rep(destination, 2L)
    U[rows, ] <- 0
    U[cbind(rows, labels)] <- 1
    value <- objective(U)
    if (value <= tail(trace, 1L) + tolerance) break

    polished <- anchor_coordinate_descent(BBB, XX, U, clamp_squared_norm = TRUE)
    iterations <- iterations + polished$iter
    polished_value <- objective(polished$U)
    if (polished_value >= value) {
      fit <- polished
      value <- polished_value
    } else {
      fit$label[rows] <- labels
      fit$U <- U
    }
    trace <- c(trace, value)
    swaps <- swaps + (destination == 0L)
    joint_moves <- joint_moves + (destination != 0L)
  }

  fit$iter <- iterations
  fit$obj <- trace
  fit$pairwise <- list(best_objective = trace, swaps = swaps, joint_moves = joint_moves,
                       candidate_pairs = nrow(pairs))
  fit
}
