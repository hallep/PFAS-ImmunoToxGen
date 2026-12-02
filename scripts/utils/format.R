##################################################
# Label formatting
##################################################

library(stringr)

# Chemicals of interest
CHEMICALS = c("PFOA", "PFOS", "PFHpS")

# Full chemical name
chem.name = function(chemical = "") {
    if (chemical == "") {
        return("")
    }

    full.name = switch(
        chemical,
        PFOA = "Perfluorooctanoic acid",
        PFOS = "Perfluorooctanesulfonic acid",
        PFHpS = "Perfluoroheptanesulfonic acid"
    )

    return(sprintf("%s (%s)", full.name, chemical))
}

# Doses
concentrations = function(chemical) {
    return(switch(
        chemical,
        PFOA = c(control = 0, low = 100, medium = 250, high = 400),
        PFOS = c(control = 0, low = 300, medium = 400, high = 500),
        PFHpS = c(control = 0, low = 400, medium = 550, high = 700),
        c()
    ))

}

metric.desc = function(variable) {
    return(switch(
        variable,
        low = "Low Dose Concentration",
        medium = "Medium Dose Concentration",
        high = "High Dose Concentration",
        conc = "Concentration-Dependent Expression",
        time = "Exposure Duration-Dependent Expression",
        conc.time = "Dose x Exposure Duration"
    ))
}

variable.desc = function(chemical = "", variable = "", details = TRUE) {
    if ((chemical == "") | (variable == "")) {
        return("")
    }

    vsplit = strsplit(variable, "_")[[1]]

    # Continuous
    if (length(vsplit) == 1) {
        return(metric.desc(variable))
    }

    # variable
    doses = concentrations(chemical)
    metric = switch(
        vsplit[1],
        conc = case_when(
            as.numeric(vsplit[2]) == doses["low"] ~ metric.desc("low"),
            as.numeric(vsplit[2]) == doses["medium"] ~ metric.desc("medium"),
            as.numeric(vsplit[2]) == doses["high"] ~ metric.desc("high")
        ),
        time = "Exposure Duration"
    )

    # variable levels
    levels = switch(
        vsplit[1],
        time = c(24, 48, 72),
        conc = doses
    )

    # variable level units
    units = switch(
        vsplit[1],
        time = "hr",
        conc = "uM"
    )

    # Discrete factors
    if (length(vsplit) == 4) {
        if (details) {
            return(sprintf("%s: %s %s vs. %s %s", metric, vsplit[2], units, vsplit[4], units))
        } else {
            return(metric)
        }
    }

    # Discrete interactions
    if (vsplit[1] == "condition") {

        dose.1 = str_extract(vsplit[2], "(?<=dose)[0-9]+(?=time)")
        time.1 = str_extract(vsplit[2], "(?<=time)[0-9]+(?=$)")

        dose.2 = str_extract(vsplit[4], "(?<=dose)[0-9]+(?=time)")
        time.2 = str_extract(vsplit[4], "(?<=time)[0-9]+(?=$)")

        # Same dose, different durations
        if (dose.1 == dose.2) {
            return(sprintf("%s uM: %s hr vs. %s hr", dose.1, time.1, time.2))
        }

        # Same duration, different doses
        if (time.1 == time.2) {
            return(sprintf("%s hr: %s uM vs. %s uM", time.1, dose.1, dose.2))
        }

        # Different doses + durations
        return(sprintf("%s uM (%s hr) vs. %s uM (%s hr)", dose.1, time.1, dose.2, time.2))
    }

    return("")
}

