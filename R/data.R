#' HF-ACTION recurrent hospitalization dataset
#'
#' @description
#' The Heart Failure: A Controlled Trial Investigating Outcomes of Exercise Training
#' (HF-ACTION) study was conducted between 2003--2007 to investigate whether
#' adding exercise training to usual care improves cardiovascular outcomes in patients
#' with chronic heart failure (O'Connor et al., 2009).
#'
#' This dataset includes a high-risk subgroup of 741 nonischemic patients
#' with baseline cardiopulmonary exercise test duration less than or equal to 12 minutes.
#'
#' @details
#' Recurrent hospitalization data with death as the terminal event.
#'
#' @format A data frame with variables:
#' \describe{
#'   \item{id}{subject identifier}
#'   \item{time}{follow-up time in years}
#'   \item{status}{event indicator (0 = censoring, 1 = hospitalization, 2 = death)}
#'   \item{trt}{treatment group (0 = usual care, 1 = exercise training)}
#' }
#'
#' @references O'CONNOR, C. M., WHELLAN, D. J., LEE, K. L., KETEYIAN, S. J.,
#' COOPER, L. S., ELLIS, S. J., LEIFER, E. S.,
#' KRAUS, W. E., KITZMAN, D. W., BLUMENTHAL, J. A. et al. (2009).
#' Efficacy and safety of exercise training in
#' patients with chronic heart failure: Hf-action randomized controlled trial.
#' J. Am. Med. Assoc. 301, 1439--1450.
#'
#' @seealso \code{\link{hfaction_SAA_cpx12}}
"hfaction_cpx12"



#' HF-ACTION serious adverse arrhythmic event dataset
#'
#' @description
#' The Heart Failure: A Controlled Trial Investigating Outcomes of Exercise Training
#' (HF-ACTION) study was conducted between 2003--2007 to investigate whether
#' adding exercise training to usual care improves cardiovascular outcomes in patients
#' with chronic heart failure (O'Connor et al., 2009).
#'
#' The `WA` package includes two datasets from a high-risk subgroup of 741
#' nonischemic patients with baseline cardiopulmonary exercise test duration
#' less than or equal to 12 minutes.
#'
#' @details
#' Serious adverse arrhythmic event (SAA) data with death as the terminal event.
#'
#' @format A data frame with variables:
#' \describe{
#'   \item{id}{subject identifier}
#'   \item{time}{follow-up time in years}
#'   \item{status}{event indicator (0 = censoring, 1 = serious adverse arrhythmic event, 2 = death)}
#'   \item{trt}{treatment group (0 = usual care, 1 = exercise training)}
#' }
#'
#' @references O'CONNOR, C. M., WHELLAN, D. J., LEE, K. L., KETEYIAN, S. J.,
#' COOPER, L. S., ELLIS, S. J., LEIFER, E. S.,
#' KRAUS, W. E., KITZMAN, D. W., BLUMENTHAL, J. A. et al. (2009).
#' Efficacy and safety of exercise training in
#' patients with chronic heart failure: Hf-action randomized controlled trial.
#' J. Am. Med. Assoc. 301, 1439--1450.
#'
#' @seealso \code{\link{hfaction_cpx12}}
"hfaction_SAA_cpx12"

