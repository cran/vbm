#' National Child Development Survey (NCDS) Data
#'
#' The National Child Development Survey (NCDS) is a longitudinal study of
#' individuals born in the United Kingdom during the week of 3-9 March 1958.
#' The original study collected information on educational attainment,
#' familial backgrounds, and socioeconomic and health well-being for 17,415
#' individuals.
#'
#' @details
#' Following Battistin and Sianesi (2011), the data were pre-processed to
#' obtain a subset of 3,642 males who were employed in 1991 and had complete
#' educational attainment and wage information. Missing covariates were
#' imputed a single time using Multiple Imputation by Chained Equations
#' (MICE; Buuren and Groothuis-Oudshoorn, 2010).
#'
#' \strong{Outcome Variable:}
#' \itemize{
#'   \item \code{wage}: Log gross hourly wage in British Pounds.
#' }
#'
#' \strong{Treatment Variables:}
#' \itemize{
#'   \item \code{Dany} (binary): Indicator of any academic qualification.
#'         Levels: 1 = qualification (n = 2,399), 0 = no qualification
#'         (n = 1,243).
#' }
#'
#' \strong{Covariates (Pre-treatment Confounders):}
#' \itemize{
#'   \item \code{white}: Indicator of self-identified white race.
#'   \item \code{maemp}: Mother's employment status in 1974.
#'   \item \code{scht}: School type attended at age 16.
#'   \item \code{qmab}, \code{qmab2}: Mathematics test scores at ages 7 and 11.
#'   \item \code{qvab}, \code{qvab2}: Reading test scores at ages 7 and 11.
#'   \item \code{paed_u}, \code{maed_u}: Father and mother's years of education.
#'   \item \code{sib_u}: Number of siblings.
#'   \item \code{agepa}, \code{agema}: age of father and mother in 1974.
#'
#' }
#'
#' Use \code{str(NCDS)} to inspect the full structure of the dataset.
#'
#' @source Battistin, E., & Sianesi, B. (2011). Misclassified Treatment
#'         Status and Treatment Effects: An Application to Returns to
#'         Education in the United Kingdom. \emph{Review of Economics and
#'         Statistics}, 93(2), 495-509.
#'
#' @references
#' https://cls.ucl.ac.uk/cls-studies/1958-national-child-development-study/
#'
#' Battistin E, Sianesi B. (2011). Misclassified Treatment Status and Treatment Effects: an Application
#' to Returns to Education in the United Kindom. Review of Economics and Statistics, 93(2), 495-509.
#'
#' Battistin E, Sianesi B. (2012). Replication data for: Misclassified Treatment Status and Treatment
#' Effects: an Application to Returns to Education in the United Kindom. URL https://doi.org.10.7910/DVN/EPCYUL.
#'
#' @format A data frame with 3,642 rows and 14 columns.
"ncds"

#' NHANES 2013-2014 Mercury and Fish Consumption Data
#'
#' A cleaned subset of data from the 2013-2014 National Health and Nutrition
#' Examination Survey (NHANES), used for sensitivity analysis in causal
#' inference studies of fish consumption on blood mercury levels.
#'
#' @format A data frame with 1,107 rows and 9 columns:
#' \describe{
#'   \item{Y}{Total blood mercury (in log2 scale, micrograms per liter).
#'         A one-unit difference implies a twofold difference in total blood
#'         mercury.}
#'   \item{treatment}{Binary indicator of fish/shellfish consumption in the
#'         preceding month. 1 = more than 12 servings, 0 = 12 or fewer servings.}
#'   \item{gender}{Participant gender.}
#'   \item{age}{Participant age in years.}
#'   \item{income}{Household income level.}
#'   \item{income.missing}{Whether income data is missing.}
#'   \item{race}{Participant race/ethnicity.}
#'   \item{education}{Educational attainment level.}
#'   \item{smoking.now}{Current smoking status.}
#'   \item{smoking.ever}{Lifetime smoking history (ever smoked or not).}
#' }
#'
#' @details
#' The outcome variable is total blood mercury measured in micrograms per liter,
#' transformed to log2 scale. An estimated treated-control outcome difference of
#' one implies that a treated person's total blood mercury is twice that of a
#' control.
#'
#' The treatment variable indicates whether an individual consumed more than
#' 12 servings of fish or shellfish in the month preceding the survey.
#'
#' The dataset contains:
#' - 234 treated units (consumed larger than 12 servings of fish/shellfish)
#' - 873 control units (consumed no larger than 12 servings of fish/shellfish)
#'
#' Demographic variables (gender, age, income, race, education, and smoking
#' history) are included as covariates to adjust for non-random treatment
#' assignment. These are commonly used to estimate propensity score weights
#' via logistic regression for causal analyses of fish consumption on blood
#' mercury levels.
#'
#' @source
#' National Health and Nutrition Examination Survey (NHANES) 2013-2014.
#' \url{https://www.cdc.gov/nchs/nhanes/}
#'
#' @references
#' Original study describing this data preprocessing approach. (Add citation
#' if available.)
#'
#' @examples
#' data("nhanes.clean")
#' head(nhanes.clean)
"nhanes.clean"
