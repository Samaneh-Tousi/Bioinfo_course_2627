# R Basics & Environment

**R** is a powerful and widely used programming language for **data analysis, statistics, visualization, and bioinformatics**.

**Why is it called R?**
R was developed by **Ross Ihaka** and **Robert Gentleman** at the University of Auckland in the early 1990s. The name comes from the first letter of both of their first names and is also a reference to the earlier statistical programming language **S**.
In 1995, it became an open source code by **Martin Mächler**.

## Introduction to RStudio

Before learning R programming, it is important to understand the **RStudio interface**.

RStudio is an integrated development environment (IDE) for R that helps you:

- write code
- run analyses
- visualize results
- manage files and packages

---

## The RStudio Interface

<p align="center">
  <img src="../assets/rstudio_interface.png" width="900">
</p>

<p align="center">
  <em>Overview of the main sections of the RStudio interface.</em>
</p>

---

## Main Parts of RStudio

### 1. Source Pane (Top Left)

The **Source Pane** is where you write and edit R scripts.

You can:

- save your code
- organize analyses
- run selected lines or entire scripts

Example:

```r
x <- 5
y <- 10

x + y
```

### Creating and running an R script

An R script is a file that contains R code and can be saved and reused later.

To create a new R script, go to:

```text
File > New File > R Script
```

To save the script:

```text
File > Save As
```

R scripts are saved with the `.R` extension.

For example:

```text
Bulkseq_DE_Analysis.R
```

To run a line of code, place your cursor on that line and press:

```text
Ctrl + Enter
```

On macOS:

```text
Cmd + Enter
```

You can also select multiple lines and run them together using the **Run** button in the Source pane.

### Comments in R

Comments can be added to R code using the `#` symbol.

R ignores anything written after `#` on the same line. This means comments are not run as code.

Comments are useful for writing notes to yourself or explaining what your code does and making your analysis easier to understand later.

```r
x <- 5  # store the value 5 in x

# Calculate the square of x
x^2
```

#### Assignment and Comparison Operators in R

In R, `<-` is called the **assignment operator**. It is used to store a value inside an object.

```r
x <- 5
```

This means that the value `5` is assigned to the object `x`.

The `<-` operator is preferred in R because it clearly shows the direction of assignment: the value on the right is stored in the object on the left. It is also the traditional and most commonly used style in R scripts, tutorials, and package documentation.

---

### 2. Console Pane (Bottom Left)

The **Console** is where R executes commands immediately.

You can:

- test small pieces of code
- see outputs
- view warnings and errors

Example:

```r
mean(c(1, 2, 3, 4, 5))
```

Output:

```r
[1] 3
```

The Console is useful for quickly testing commands, but code that you want to keep should normally be written in an R script.

You can use the **up arrow** on your keyboard to retrieve commands that you previously entered in the Console.

---

### 3. Environment Pane (Top Right)

The **Environment Pane** stores all objects created during the current R session.

These objects may include:

- variables
- vectors
- data frames
- functions

* A variable is a named object that stores a value in R.
* A vector is a collection of values stored together in one object.


Think of the environment as a desk with labeled boxes holding your data and results.

<p align="center">
  <img src="../assets/r_environment.png" width="600">
</p>

<p align="center">
  <em>The R environment stores objects such as x, data, and scores.</em>
</p>


## Why the Environment Matters

Understanding the R environment helps you:

- track your variables
- organize analyses
- avoid overwriting objects
- debug errors more easily

---

### 4. Files, Plots, Packages, and Help Pane (Bottom Right)

This pane contains several useful tabs:

| Tab | Purpose |
|---|---|
| Files | Manage project files |
| Plots | Display graphs and visualizations |
| Packages | Install and load packages |
| Help | Access R documentation |
| Viewer | Display HTML outputs |

---

### 5. Toolbar

The toolbar provides quick access to common actions such as:

- creating new scripts
- saving files
- running code
- installing packages

---

