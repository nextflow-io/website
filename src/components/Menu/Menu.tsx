import React, { useEffect, useState, useRef } from "react";
import "./menu.css";
import Hamburger from "../Hamburger";
import AnnouncementBanner from "../AnnouncementBanner";

const Menu = ({}) => {
  const [isVisible, setIsVisible] = useState(true);
  const [hasScrolled, setHasScrolled] = useState(false);
  const [isMenuOpen, setIsMenuOpen] = useState(false);
  const [isMobile, setIsMobile] = useState(false);
  const [activeDropdown, setActiveDropdown] = useState<number | null>(null);
  const lastScrollTop = useRef(0);
  const headerRef = useRef<HTMLDivElement>(null);
  const dropdownRefs = useRef<Array<HTMLLIElement | null>>([null, null, null]);

  useEffect(() => {
    const checkMobile = () => {
      setIsMobile(window.innerWidth <= 767);
    };
    checkMobile();
    window.addEventListener("resize", checkMobile);
    return () => {
      window.removeEventListener("resize", checkMobile);
    };
  }, []);

  useEffect(() => {
    setActiveDropdown(null);
  }, [isMobile]);

  useEffect(() => {
    if (isMobile) {
      const handleGlobalClick = (e: MouseEvent) => {
        if (activeDropdown !== null) {
          const activeDropdownElement = dropdownRefs.current[activeDropdown];
          if (activeDropdownElement && !activeDropdownElement.contains(e.target as Node)) {
            setActiveDropdown(null);
          }
        }
      };

      document.addEventListener('click', handleGlobalClick);
      return () => {
        document.removeEventListener('click', handleGlobalClick);
      };
    }
  }, [isMobile, activeDropdown]);

  useEffect(() => {
    if (!isMobile) {
      const handleDesktopClickOutside = (e: MouseEvent) => {
        if (activeDropdown !== null) {
          const activeDropdownElement = dropdownRefs.current[activeDropdown];
          if (activeDropdownElement && !activeDropdownElement.contains(e.target as Node)) {
            setActiveDropdown(null);
          }
        }
      };

      document.addEventListener('click', handleDesktopClickOutside);
      return () => {
        document.removeEventListener('click', handleDesktopClickOutside);
      };
    }
  }, [isMobile, activeDropdown]);

  useEffect(() => {
    const handleScroll = () => {
      const scrollTop = window.scrollY;

      if (scrollTop > 10 && !hasScrolled) {
        setHasScrolled(true);
      } else if (scrollTop <= 10 && hasScrolled) {
        setHasScrolled(false);
      }

      if (scrollTop > 200) {
        if (scrollTop > lastScrollTop.current) {
          setIsVisible(false);
        } else {
          setIsVisible(true);
        }
      } else {
        setIsVisible(true);
      }

      lastScrollTop.current = scrollTop <= 0 ? 0 : scrollTop;
    };

    if (!isMenuOpen) {
      window.addEventListener("scroll", handleScroll, { passive: true, capture: true });
      document.body.style.overflowY = "auto";
      handleScroll();
    } else {
      window.removeEventListener("scroll", handleScroll, { capture: true } as EventListenerOptions);
    }

    return () => {
      window.removeEventListener("scroll", handleScroll, { capture: true } as EventListenerOptions);
    };
  }, [hasScrolled, isMenuOpen]);

  const toggleMobileMenu = () => {
    setIsMenuOpen(!isMenuOpen);

    if (!isMenuOpen) {
      setIsVisible(true);
    }
  };

  const handleDropdownClick = (e: React.MouseEvent | React.TouchEvent, index: number) => {
    e.preventDefault();
    e.stopPropagation();
    setActiveDropdown(activeDropdown === index ? null : index);
  };

  const handleMenuItemClick = (e: React.MouseEvent) => {
    e.stopPropagation();
  };

  const headerClasses = `navbar navbar-inverse navbar-fixed-top header-container
    ${!isVisible ? "header-hidden" : ""}
    ${isMenuOpen ? "menu-open" : ""}`;

  const handleLiClick = (e: React.MouseEvent, index: number) => {
    if (isMobile) {
      if ((e.target as HTMLElement).tagName === 'LI') {
        e.preventDefault();
        e.stopPropagation();
        setActiveDropdown(activeDropdown === index ? null : index);
      }
    }
  };

  const setDropdownRef = (index: number) => (el: HTMLLIElement | null) => {
    dropdownRefs.current[index] = el;
  };

  const handleTouchStart = (e: React.TouchEvent, index: number) => {
    if (isMobile) {
      handleDropdownClick(e, index);
    }
  };

  const toggleTheme = () => {
    const theme = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
    document.documentElement.dataset.theme = theme;
    try {
      localStorage.setItem("theme", theme);
    } catch {}
  };

  // Icon is picked by CSS from <html data-theme>, so server and client render the same markup
  const themeToggle = (
    <li>
      <button
        type="button"
        className="theme-toggle"
        onClick={toggleTheme}
        title="Toggle dark mode"
        aria-label="Toggle dark mode"
      >
        <i className="fa fa-moon-o light-only hidden-xs" aria-hidden="true"></i>
        <svg
          className="dark-only hidden-xs"
          xmlns="http://www.w3.org/2000/svg"
          width="1em"
          height="1em"
          viewBox="0 0 24 24"
          aria-hidden="true"
        >
          <path d="M0 0h24v24H0z" fill="none" />
          <path
            fill="currentColor"
            d="m5.64 17l-.71.71a1 1 0 0 0 0 1.41a1 1 0 0 0 1.41 0l.71-.71A1 1 0 0 0 5.64 17M5 12a1 1 0 0 0-1-1H3a1 1 0 0 0 0 2h1a1 1 0 0 0 1-1m7-7a1 1 0 0 0 1-1V3a1 1 0 0 0-2 0v1a1 1 0 0 0 1 1M5.64 7.05a1 1 0 0 0 .7.29a1 1 0 0 0 .71-.29a1 1 0 0 0 0-1.41l-.71-.71a1 1 0 0 0-1.41 1.41Zm12 .29a1 1 0 0 0 .7-.29l.71-.71a1 1 0 1 0-1.41-1.41l-.64.71a1 1 0 0 0 0 1.41a1 1 0 0 0 .66.29ZM21 11h-1a1 1 0 0 0 0 2h1a1 1 0 0 0 0-2m-9 8a1 1 0 0 0-1 1v1a1 1 0 0 0 2 0v-1a1 1 0 0 0-1-1m6.36-2A1 1 0 0 0 17 18.36l.71.71a1 1 0 0 0 1.41 0a1 1 0 0 0 0-1.41ZM12 6.5a5.5 5.5 0 1 0 5.5 5.5A5.51 5.51 0 0 0 12 6.5m0 9a3.5 3.5 0 1 1 3.5-3.5a3.5 3.5 0 0 1-3.5 3.5"
          />
        </svg>
        <span className="visible-xs">Toggle dark mode</span>
      </button>
    </li>
  );

  return (
    <div id="header" ref={headerRef} className={headerClasses} role="navigation">
      <AnnouncementBanner />
      <div className="container ">
        <div className="navbar-header">
          {isMobile && (
            <div className="mobile-menu-toggle bottom-20">
              <Hamburger isOpen={isMenuOpen} toggleMenu={toggleMobileMenu} />
            </div>
          )}
          <a className="navbar-brand max-w-[155px] flex items-center" href="/index.html">
            <img src="/img/nextflow.svg" title="Nextflow Logo" className="mt-1 light-only" />
            <img src="/img/nextflow_darkbg.svg" title="Nextflow Logo" className="mt-1 dark-only" />
          </a>
        </div>
        <div className={`navbar-collapse ${isMenuOpen && isMobile ? "in" : "collapse"}`}>
          <ul className="nav navbar-nav py-2">
            <li className="show animated ">
              <a href="https://docs.seqera.io/nextflow/" className="text-black" target="_blank" tabIndex={0}>
                Documentation
                <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
              </a>
            </li>
            <li className="show animated ">
              <a href="https://training.nextflow.io" target="_blank" tabIndex={0}>
                Training
                <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
              </a>
            </li>
            <li className="show animated ">
              <a href="https://community.seqera.io/tag/nextflow" target="_blank" tabIndex={0}>
                Forums
                <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink externalLink inline-block" />
              </a>
            </li>
            <li
              ref={setDropdownRef(0)}
              className={`dropdown show ${activeDropdown === 0 ? "open" : ""}`}
              onClick={(e) => handleLiClick(e, 0)}
            >
              <a
                href="#"
                className="dropdown-toggle"
                data-toggle="dropdown"
                aria-haspopup="true"
                aria-expanded={activeDropdown === 0 ? "true" : "false"}
                tabIndex={0}
                onClick={(e) => handleDropdownClick(e, 0)}
                onTouchStart={(e) => handleTouchStart(e, 0)}
              >
                <span className="menu-label">Examples</span>
                <img src="/img/assets/angle-down.svg" alt="Expand" className="dropdown-icon inline-block" />
              </a>
              <ul className="dropdown-menu" role="menu" onClick={handleMenuItemClick}>
                <li>
                  <a href="/basic-pipeline.html" tabIndex={0}>
                    Basic pipeline
                  </a>
                </li>
                <li>
                  <a href="/mixing-scripting-languages.html" tabIndex={0}>
                    Mixing scripting languages
                  </a>
                </li>
                <li>
                  <a href="/blast-pipeline.html" tabIndex={0}>
                    BLAST pipeline
                  </a>
                </li>
                <li>
                  <a href="/rna-seq-pipeline.html" tabIndex={0}>
                    RNA-Seq pipeline
                  </a>
                </li>
                <li>
                  <a href="/machine-learning-pipeline.html" tabIndex={0}>
                    Machine Learning pipeline
                  </a>
                </li>
                <li>
                  <a href="http://nextflow-io.github.io/patterns/index.html" target="_blank" tabIndex={0}>
                    Implementation patterns
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
              </ul>
            </li>

            <li
              ref={setDropdownRef(1)}
              className={`dropdown show ${activeDropdown === 1 ? "open" : ""}`}
              onClick={(e) => handleLiClick(e, 1)}
            >
              <a
                href="#"
                className="dropdown-toggle"
                data-toggle="dropdown"
                aria-haspopup="true"
                aria-expanded={activeDropdown === 1 ? "true" : "false"}
                tabIndex={0}
                onClick={(e) => handleDropdownClick(e, 1)}
                onTouchStart={(e) => handleTouchStart(e, 1)}
              >
                <span className="menu-label">Tools</span>
                <img src="/img/assets/angle-down.svg" alt="Expand" className="dropdown-icon inline-block" />
              </a>
              <ul className="dropdown-menu" role="menu" onClick={handleMenuItemClick}>
                <li>
                  <a href="https://seqera.io/pipelines/" target="_blank" tabIndex={0}>
                    Pipelines
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
                <li>
                  <a href="https://seqera.io/containers/" target="_blank" tabIndex={0}>
                    Containers
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
                <li>
                  <a href="https://registry.nextflow.io/" target="_blank" tabIndex={0}>
                    Plugins
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
                <li>
                  <a href="https://cloud.seqera.io/?coScientist=open" target="_blank" tabIndex={0}>
                    Seqera AI
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
              </ul>
            </li>






            <li
              ref={setDropdownRef(2)}
              className={`dropdown show ${activeDropdown === 2 ? "open" : ""}`}
              onClick={(e) => handleLiClick(e, 2)}
            >
              <a
                href="#"
                className="dropdown-toggle"
                data-toggle="dropdown"
                aria-haspopup="true"
                aria-expanded={activeDropdown === 2 ? "true" : "false"}
                tabIndex={0}
                onClick={(e) => handleDropdownClick(e, 2)}
                onTouchStart={(e) => handleTouchStart(e, 2)}
              >
                <span className="menu-label">Resources</span>
                <img src="/img/assets/angle-down.svg" alt="Expand" className="dropdown-icon inline-block" />
              </a>
              <ul className="dropdown-menu" role="menu" onClick={handleMenuItemClick}>
                <li>
                  <a href="https://seqera.io/blog/tag-nextflow/" target="_blank"tabIndex={0}>
                    Blog
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
                <li>
                  <a href="https://seqera.io/podcasts/" target="_blank" tabIndex={0}>
                    Podcast
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>

                <li>
                  <a href="https://community.seqera.io/tag/nextflow" target="_blank" tabIndex={0}>
                    Community forum
                    <img
                      src="/img/assets/external-link-arrow.svg"
                      alt="External link to forum page"
                      className="externalLink  inline-block"
                    />
                  </a>
                </li>
                <li>
                  <a href="https://www.nextflow.io/slack-invite.html" target="_blank" tabIndex={0}>
                    Slack community chat
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
                <li>
                  <a href="https://nf-co.re" target="_blank" tabIndex={0}>
                    nf-core pipelines
                    <img src="/img/assets/external-link-arrow.svg" alt="External link" className="externalLink inline-block" />
                  </a>
                </li>
                <li>
                  <a href="/about-us.html" tabIndex={0}>
                    About Nextflow
                  </a>
                </li>
                <li>
                  <a href="/ambassadors.html" tabIndex={0}>
                    Nextflow Ambassadors
                  </a>
                </li>
                <li>
                  <a href="/stats.html" tabIndex={0}>
                    Usage statistics
                  </a>
                </li>
              </ul>
            </li>
            {isMobile && (
              <li className="navbar-right">
                <a href="https://github.com/nextflow-io/nextflow" title="GitHub Repository" tabIndex={0}>
                  <i className="fa fa-github hidden-xs" aria-hidden="true"></i>
                  <span className="visible-xs">GitHub repository</span>
                </a>
              </li>
            )}
            {isMobile && themeToggle}
          </ul>
          {!isMobile && (
          <ul className="navbar-right">
            {themeToggle}
            <li className="navbar-right">
              <a href="https://github.com/nextflow-io/nextflow" title="GitHub Repository" tabIndex={0}>
                <i className="fa fa-github hidden-xs" aria-hidden="true"></i>
                <span className="visible-xs">GitHub repository</span>
              </a>
              </li>
            </ul>
          )}
        </div>
      </div>
    </div>
  );
};

export default Menu;
