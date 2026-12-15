import React, { useEffect } from 'react';
import Nav from 'etna-js/components/Nav';
import {selectUser} from 'etna-js/selectors/user-selector';
import {useReduxState} from 'etna-js/hooks/useReduxState';
import DecomposeSearch from './components/decompose-search';

const Logo = () => <div id='logo'/>;


const GnomonNav = ({project_name}) => {
  let user = useReduxState( state => selectUser(state) );
  return <Nav logo={Logo} user={user} app='gnomon'>
    <div id='nav'>
      { project_name && <DecomposeSearch projectName={project_name}/> }
    </div>;
  </Nav>;
};

export default GnomonNav;
