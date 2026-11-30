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

concentrations = function(chemical) {
    return(switch(
        chemical,
        PFOA = c(control = 0, low = 100, medium = 250, high = 400),
        PFOS = c(control = 0, low = 300, medium = 400, high = 500),
        PFHpS = c(control = 0, low = 400, medium = 550, high = 700),
        c()
    ))

}

variable.desc = function(chemical = "", variable = "") {
    if ((chemical == "") | (variable == "")) {
        return("")
    }

    vsplit = strsplit(variable, "_")[[1]]

    # variable
    metric = switch(
        vsplit[1],
        conc = "Concentration",
        time = "Exposure Duration",
        conc.time = "Concentration & Duration"
    )

    # variable levels
    levels = switch(
        vsplit[1],
        time = c(24, 48, 72),
        conc = concentrations(chemical)
    )

    # variable level units
    units = switch(
        vsplit[1],
        time = "hr",
        conc = "uM"
    )

    # Interaction
    if (variable == "conc.time") {
        return(metric)
    }
    
    # Continuous
    if (length(vsplit) == 1) {
        levels.list = paste(paste(levels, units, sep = " "), collapse = ", ")
        return(sprintf("%s: %s", metric, levels.list))
    }

    # Combined groups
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

    # Discrete factors
    if (length(vsplit) == 4) {
        return(sprintf("%s: %s %s vs. %s %s", metric, vsplit[2], units, vsplit[4], units))
    }

    return("")
}
